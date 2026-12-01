# Ocean Optics Explorer

Ocean Optics Explorer is a Streamlit application for processing profiling radiometry, inspecting optical layers, and calculating hyperspectral and satellite-band remote-sensing reflectance. This software version is dated 1 December 2026. The application source code is licensed under the MIT License. See [LICENSE](LICENSE).

## Run locally with Conda

On Windows, open Anaconda Prompt or Miniconda Prompt. Create a Python 3.12 environment once, then activate it. Replace the example path with the folder where you extracted the app.

    conda create -n ocean-optics-explorer python=3.12 pip
    conda activate ocean-optics-explorer
    cd "C:\path\to\Ocean_Optics_Explorer"
    python -m pip install -r requirements.txt
    python -m streamlit run Ocean_Explorer.py

Streamlit normally opens a browser tab. If needed, open the local URL printed in the prompt, usually http://localhost:8501. Press Ctrl+C in the prompt to stop the app.

For later sessions, activate the same environment, change to the app folder, and run the Streamlit command again.

You can also create the Conda environment from the repository's environment.yml with `conda env create -f environment.yml`, then activate `Ocean_Optics_Explorer`.


## Input formats

- **ProSoft L2S (.mat).** Upload one or more calibrated ProSoft profile-mode files. The app matches observations to measured profiler tilt by timestamp and bins profiles using the selected depth settings.
- **Prepared CSV files.** The profiler can also be loaded from previously processed temperature, conductivity, downwelling irradiance (Ed), and upwelling radiance (Lu) files. Select the vertical-coordinate convention used by those files and retain a record of the upstream processing.
- **Optional external CTD.** Load a prepared CSV with a station or cast identifier, a vertical coordinate, temperature, and salinity. Select the vertical coordinate and the temperature and salinity convention of the actual columns. Record any adjustments applied upstream. This input supports hydrographic comparison independently of the profiler input format. Profile comparisons report in situ temperature and practical salinity on a common 0.5 m depth grid. The T–S diagram and water-mass analysis use conservative temperature and absolute salinity.

## Reproduce the manuscript's L2S example

The manuscript case study processes the profiler's calibrated L2S measurements directly in the app. The prepared CTD CSV supplies the hydrographic reference. The prepared-CSV option for profiler input is also available for other workflows. Follow the [included P7 example](Data_Sample/20250402_p7/README.md) to run the app with field data. Start by loading the three calibrated L2S profiles (p7a, p7b, and p7c). Use the RBR CSV for the CTD comparison. The C3 CSV is an optional input for the CDOM workflow. The example README lists the station coordinates, processing steps, and results to check.

| Setting | Value used in the example |
| --- | --- |
| Lower and upper bin edges | 1.0 m and 50.0 m |
| Bin interval | 0.5 m |
| Maximum profiler tilt | 5° |
| Maximum time gap to the nearest valid profiler tilt | 500 ms |
| Additional Ed and Lu depth offsets during binning | 0 m for both |
| Minimum Ed and Lu signals | 0.00025 and 0.000006, respectively, in source units |
| Optional within-bin spectral selection | 490 nm interquartile-range filter enabled |
| Es stability diagnostic | 490 nm, 5% threshold for absolute changes between consecutive comparable observations |
| Optical layers | L1 at 1.0–10.0 m, L2 at 1.0–4.5 m, and L3 at 1.0–25.0 m |
| Pure-water attenuation reference | Morel and Maritorena (2001), 400–700 nm product domain |

For the fixed-L2 Rrs sensitivity analysis, use the wavelength-wise median of measured Es as the reference and layer-derived Ed(0+) with the Kw constraint as the alternative. Both spectra use the same propagated water-leaving radiance. For Sentinel-3 OLCI, select the supplied OLCI relative spectral response file and follow the layer and irradiance assignments in the manuscript.

The 500 ms setting is the timestamp tolerance used in the example. The angular cutoff is specified separately in degrees. For another cast, review the unmatched and over-limit counts in the L2S diagnostics before choosing a tolerance. The Es stability check reports changes between consecutive binned observations and serves as a diagnostic.

The software archive contains source code, application configuration, and sensor response files. The example README describes the intended use of the P7 field data. Third-party sensor response files retain their applicable terms.
