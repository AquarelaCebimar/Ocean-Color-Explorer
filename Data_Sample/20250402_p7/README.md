# Ocean Optics Explorer manuscript example — station p7

This example contains the p7 field observations used in the manuscript from the 2 April 2025 campaign. The field files are provided to test the app and reproduce the manuscript case study. Contact the authors about other uses. The MIT License applies to the application source code. The full example package contains these field files. If you downloaded the software-only archive, obtain the P7 files from the linked GitHub project.

Use the Ocean Optics Explorer version dated 1 December 2026 cited in the manuscript. Follow the [installation instructions](../../README.md#run-locally-with-conda) to set up the Conda environment and run Streamlit.

## Inputs

- L2S/ contains the calibrated ProSoft profiler files for p7a, p7b, and p7c. The files are preserved byte for byte and include the Es and backscattering channels used in the case study.
- CTD/RBR_p7_comparison.csv contains only the four original columns selected for the p7 external CTD comparison. Their values are preserved. The fields are station, depth in metres, in situ temperature (temp), and practical salinity (sal). The separator is a semicolon and the decimal mark is a point.

- C3/C3_CDOM_20250402_161050_P7.csv contains the original station, depth, and CDOM values from the C3 probe for p7. The separator is a semicolon, the decimal mark is a point, and CDOM is in the source units.

## Processing the example in the app

1. Set the station latitude to -24.101879° and longitude to -45.692597°. Select the ProSoft L2S input and load all three profiler files.
2. Use depth bin edges of 1.0 and 50.0 m, a 0.5 m interval, a maximum profiler tilt of 5°, and a 500 ms maximum gap to the nearest tilt measurement. Use zero Ed and Lu depth offsets, minimum Ed and Lu signals of 0.00025 and 0.000006 in source units, respectively, and the within-bin 490 nm interquartile-range filter. Leave the separate vertical alignment offset at zero.
3. In External Validation, load the RBR CSV as Probe 1. Select the separator and decimal mark listed above. Map station, depth, temp, and sal, declare depth in metres and the input convention in situ temperature and practical salinity, and compare p7a, p7b, and p7c. The app compares both instruments on their common 0.5 m depth grid.
4. Select p7a for the optical analysis. Set L1 to 1.0–10.0 m, L2 to 1.0–4.5 m, and L3 to 1.0–25.0 m. Use the Morel and Maritorena (2001) Kw reference over 400–700 nm. Use the measured Es median or the layer-specific irradiance denominators specified in the manuscript, and select Sentinel-3 OLCI for the band comparison.
5. For the Es stability check, choose 490 nm and a 5% threshold. For the fixed-layer sensitivity check, use L2 and compare the median Es with the Kw-constrained Ed(0+) at the same propagated water-leaving radiance.

For optional CDOM input, load the C3 CSV as Probe 2 in External Validation. Map station, depth, and cdom, then select depth in metres. The app aligns CDOM with the profiler depth grid for the ancillary export.

## Verification points

- In the practical-salinity comparison, p7a achieved a salinity R² of 0.9661 and a salinity RMSE of 0.0812 on the comparison grid.
- For p7a, 48 binned Es spectra contributed to the reference median. At 490 nm, 0 of the 47 comparable consecutive pairs exceeded 5%.
- With L2 fixed, the median absolute relative Rrs difference was 18.4% across 400–700 nm.

The inventory in SHA256SUMS.txt identifies the exact input files and this README.
