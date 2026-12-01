# SPDX-License-Identifier: MIT
# Copyright (c) 2025–2026 Ana Paula Piazza Forgiarini and Áurea Maria Ciotti
"""Local, session-only conversion of ProSoft/SatVIEW profile L2S MAT files.

The output uses the same CSV schema accepted by Ocean_Explorer.py. No data are
written by this module. Buoy casts require a separate scientific workflow.
"""

from dataclasses import dataclass
from io import BytesIO
import re
import warnings

import numpy as np
import pandas as pd
from scipy.io import loadmat


WAVELENGTHS = np.arange(360, 801, dtype=float)


@dataclass(frozen=True)
class L2SSettings:
    min_depth_m: float = 0.75
    max_depth_m: float = 50.0
    bin_interval_m: float = 0.5
    max_tilt_degrees: float = 5.0
    max_time_gap_ms: float = 250.0
    ed_depth_offset_m: float = 0.786
    lu_depth_offset_m: float = 0.470
    ed_signal_min: float = 0.00025
    lu_signal_min: float = 0.000006
    spectral_iqr_filter: bool = True

    def validate(self):
        values = (
            self.min_depth_m, self.max_depth_m, self.bin_interval_m,
            self.max_tilt_degrees, self.max_time_gap_ms,
            self.ed_depth_offset_m, self.lu_depth_offset_m,
            self.ed_signal_min, self.lu_signal_min,
        )
        if not all(np.isfinite(x) for x in values):
            raise ValueError("All L2S preprocessing settings must be finite numbers.")
        if self.min_depth_m < 0 or self.max_depth_m <= self.min_depth_m:
            raise ValueError("The maximum depth must exceed the minimum depth.")
        if self.bin_interval_m <= 0 or self.max_time_gap_ms < 0:
            raise ValueError("Bin interval must be positive and time tolerance non-negative.")
        if self.max_tilt_degrees < 0 or min(self.ed_signal_min, self.lu_signal_min) < 0:
            raise ValueError("Tilt and signal thresholds must be non-negative.")


class MemoryCSV(BytesIO):
    """A minimal uploaded-file adapter for the app's existing CSV pathway."""

    def __init__(self, name, frame):
        self.name = name
        content = frame.to_csv(index=False, na_rep="NA").encode("utf-8")
        super().__init__(content)
        self.size = len(content)


def _station_id(filename):
    stem = re.sub(r"_L2s$", "", filename.rsplit(".", 1)[0], flags=re.IGNORECASE)
    stem = re.sub(r"_?EsEdLu_?", "_", stem, flags=re.IGNORECASE)
    return re.sub(r"_+", "_", stem).strip("_").lower()


def _milliseconds(timetag):
    value = np.asarray(timetag, dtype=float).reshape(-1)
    hours = np.floor(value / 1e7)
    minutes = np.floor(value / 1e5) % 100
    seconds = np.floor(value / 1e3) % 100
    millis = value % 1000
    valid = (np.isfinite(value) & (value == np.floor(value)) &
             (hours >= 0) & (hours < 24) & (minutes < 60) & (seconds < 60))
    result = hours * 3600000 + minutes * 60000 + seconds * 1000 + millis
    result[~valid] = np.nan
    return result


def _read_sensor(hdf, prefixes, *, depth_from=None):
    prefix = next((p for p in prefixes if hasattr(hdf, p + "_data")), None)
    if prefix is None:
        raise ValueError("Missing L2S sensor: " + "/".join(prefixes))
    values = np.asarray(getattr(hdf, prefix + "_data"), dtype=float)
    if values.ndim == 1:
        values = values[:, None]
    times = _milliseconds(getattr(hdf, prefix + "_timetag2"))
    depth_prefix = depth_from or prefix
    depths = np.asarray(getattr(hdf, depth_prefix + "_depth"), dtype=float).reshape(-1)
    if values.shape[0] != len(times) or len(times) != len(depths):
        raise ValueError(f"Inconsistent L2S array lengths for {prefix}.")
    fields = np.asarray(getattr(hdf, prefix + "_fields")).reshape(-1)
    return {"prefix": prefix, "values": values, "times": times,
            "depths": depths, "fields": fields}


def _tilt_keep(sensor, tilt, settings):
    tilt_times = tilt["times"]
    tilt_values = tilt["values"][:, 0]
    valid = np.isfinite(tilt_times) & np.isfinite(tilt_values)
    if not valid.any():
        raise ValueError("The L2S file contains no valid timestamped tilt values.")
    order = np.argsort(tilt_times[valid])
    reference_times = tilt_times[valid][order]
    reference_tilt = tilt_values[valid][order]
    obs_times = sensor["times"]
    keep = np.zeros(len(obs_times), dtype=bool)
    matched = np.zeros(len(obs_times), dtype=bool)
    valid_obs = np.isfinite(obs_times)
    if valid_obs.any():
        pos = np.searchsorted(reference_times, obs_times[valid_obs], side="right")
        before = np.clip(pos - 1, 0, len(reference_times) - 1)
        after = np.clip(pos, 0, len(reference_times) - 1)
        choose_after = (np.abs(obs_times[valid_obs] - reference_times[after]) <
                        np.abs(obs_times[valid_obs] - reference_times[before]))
        nearest = np.where(choose_after, after, before)
        gap = np.abs(obs_times[valid_obs] - reference_times[nearest])
        matched[valid_obs] = gap <= settings.max_time_gap_ms
        keep[valid_obs] = matched[valid_obs] & (
            reference_tilt[nearest] <= settings.max_tilt_degrees
        )
    report = {"total": int(len(obs_times)), "kept": int(keep.sum()),
              "unmatched": int((~matched).sum()),
              "over_tilt": int((matched & ~keep).sum())}
    return keep, report


def _interpolate_spectra(sensor):
    native = np.asarray(sensor["fields"], dtype=float)
    values = sensor["values"]
    if values.shape[1] != len(native):
        raise ValueError(f"Wavelength/data mismatch in {sensor['prefix']}.")
    order = np.argsort(native)
    native = native[order]
    values = values[:, order]
    if np.any(np.diff(native) <= 0):
        raise ValueError(f"Repeated wavelengths in {sensor['prefix']}.")
    result = np.full((len(values), len(WAVELENGTHS)), np.nan)
    for i, row in enumerate(values):
        valid = np.isfinite(row)
        if valid.sum() >= 2:
            result[i] = np.interp(WAVELENGTHS, native[valid], row[valid])
    return result


def _bin_sensor(depths, values, station, settings, *, spectral=False, qc=None):
    steps = int(np.floor((settings.max_depth_m - settings.min_depth_m) /
                         settings.bin_interval_m + 1e-9))
    edges = settings.min_depth_m + np.arange(steps + 1) * settings.bin_interval_m
    if steps < 1 or steps > 2000:
        raise ValueError("Choose a bin range with 1 to 2000 depth intervals.")
    centres = (edges[:-1] + edges[1:]) / 2
    result = np.full((steps, values.shape[1]), np.nan)
    for i, (lower, upper) in enumerate(zip(edges[:-1], edges[1:])):
        # Match the original R routine's open depth interval.
        subset = values[(depths > lower) & (depths < upper)]
        if not len(subset):
            continue
        if spectral:
            if settings.spectral_iqr_filter:
                reference = subset[:, 130]  # 490 nm in the 360..800 nm grid.
                valid_490 = np.isfinite(reference)
                if qc is not None:
                    qc["missing_490"] += int((~valid_490).sum())
                subset = subset[valid_490]
                reference = reference[valid_490]
                if not len(subset):
                    continue
                if len(subset) >= 4:
                    q1, q3 = np.quantile(reference, [0.25, 0.75])
                    within_iqr = (reference >= q1) & (reference <= q3)
                    if qc is not None:
                        qc["outside_490_iqr"] += int((~within_iqr).sum())
                    subset = subset[within_iqr]
        else:
            # Preserve the original R scalar-bin rule for numerical comparison.
            reference = subset[:, 0]
            finite = reference[np.isfinite(reference)]
            if not len(finite):
                continue
            q1, q3 = np.quantile(finite, [0.25, 0.75])
            subset = subset[(reference > q1) & (reference < q3)]
            if not len(subset):
                continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            result[i] = np.nanmedian(subset, axis=0)
    frame = pd.DataFrame(result, columns=(
        [f"X{int(w)}" for w in WAVELENGTHS] if spectral else ["value"]
    ))
    frame.insert(0, "Depth", centres)
    frame.insert(0, "station_id", station)
    return frame


def convert_profile_l2s(content, filename, settings=None):
    """Return app-ready frames and a QC report for one ProSoft profile L2S."""
    settings = settings or L2SSettings()
    settings.validate()
    if not filename.lower().endswith(".mat"):
        raise ValueError("Upload a ProSoft L2S .mat file.")
    if "perfil" not in filename.lower():
        raise ValueError("This L2S pathway currently supports Perfil files only.")
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=".*UTF-8.*")
            hdf = loadmat(BytesIO(content), squeeze_me=True, struct_as_record=False)["hdfdata"]
    except (KeyError, ValueError, OSError) as error:
        raise ValueError(f"Cannot read the L2S MAT structure: {error}") from error
    tilt = _read_sensor(hdf, ["ABS_TILT_downcast"])
    sensors = {
        "temp": _read_sensor(hdf, ["T_downcast"]),
        "cond": _read_sensor(hdf, ["COND_downcast"]),
        "ed": _read_sensor(hdf, ["ED_hyperspectral_downcast", "ED_downcast"]),
        "lu": _read_sensor(hdf, ["LU_hyperspectral_downcast", "LU_downcast"]),
        "beta_b": _read_sensor(hdf, ["BETA_BLUE_downcast"]),
        "beta_g": _read_sensor(hdf, ["BETA_GREEN_downcast"]),
        "beta_r": _read_sensor(hdf, ["BETA_RED_downcast"]),
    }
    ed_prefix = sensors["ed"]["prefix"]
    sensors["es"] = _read_sensor(
        hdf, ["ES_hyperspectral_downcast", "ES_downcast"], depth_from=ed_prefix
    )
    station = _station_id(filename)
    frames = {}
    qc = {}
    for name, sensor in sensors.items():
        keep, qc[name] = _tilt_keep(sensor, tilt, settings)
        depths = sensor["depths"].copy()
        if name == "ed":
            depths -= settings.ed_depth_offset_m
        elif name == "lu":
            depths -= settings.lu_depth_offset_m
        spectral = name in ("ed", "lu", "es")
        if spectral:
            qc[name]["missing_490"] = 0
            qc[name]["outside_490_iqr"] = 0
        values = _interpolate_spectra(sensor) if spectral else sensor["values"].copy()
        if name == "ed":
            values[values < settings.ed_signal_min] = np.nan
        elif name == "lu":
            values[values < settings.lu_signal_min] = np.nan
        frame = _bin_sensor(depths[keep], values[keep], station, settings,
                            spectral=spectral, qc=qc[name] if spectral else None)
        if not spectral:
            frame = frame.rename(columns={"value": {
                "temp": "Temperature", "cond": "Conductivity",
                "beta_b": "X470", "beta_g": "X532", "beta_r": "X700"
            }[name]})
        frames[name] = frame
    beta = frames.pop("beta_b")
    for name in ("beta_g", "beta_r"):
        beta = beta.merge(frames.pop(name), on=["station_id", "Depth"],
                          how="outer", validate="one_to_one")
    frames["beta"] = beta
    return frames, qc


def prepare_l2s_uploads(uploaded_files, settings=None):
    """Prepare multiple profile casts for process_uploaded_files without disk I/O."""
    if not uploaded_files:
        raise ValueError("Select at least one L2S file.")
    collections = {name: [] for name in ("temp", "cond", "ed", "lu", "es", "beta")}
    reports = {}
    for uploaded in uploaded_files:
        frames, qc = convert_profile_l2s(uploaded.getvalue(), uploaded.name, settings)
        station = frames["temp"]["station_id"].iloc[0]
        if station in reports:
            raise ValueError(f"Duplicate station identifier from L2S filenames: {station}")
        reports[station] = qc
        for name in collections:
            collections[name].append(frames[name])
    combined = {name: pd.concat(parts, ignore_index=True)
                for name, parts in collections.items()}
    core = [MemoryCSV(f"{name}.csv", combined[name])
            for name in ("temp", "cond", "ed", "lu")]
    return core, MemoryCSV("es.csv", combined["es"]), MemoryCSV("beta.csv", combined["beta"]), reports
