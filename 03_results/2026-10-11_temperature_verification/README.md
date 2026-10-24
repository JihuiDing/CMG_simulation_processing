# Verification of TEMP generated from the sampled temperature gradient (2026-10-11, Claude)

The human regenerated all 96 `*_TEMP.dat` files in `01_data/geothermal_Vienna/processed/pre_properties/` on 2026-10-10.
They used step 2 of `02_code/notebooks/pre2_extract_rels_from_finit_Vienna2.ipynb` (TEMP = Temp_grad * Z + 11, every cell, 4 decimals).

Checked with `02_code/scripts/qc_verify_temperature.py`; per-file results are in `verify_TEMP_vs_gradient.csv`:
- All 96 files pass. Each has 792,856 values, no zero cells and no NUL bytes.
- Every cell equals Temp_grad * Z + 11 to within the 4-decimal rounding (max difference 5.0e-05 C).
  - Temp_grad comes from `raw/from_Petrel/260904_realization_sampled_parameters.csv`.
  - Z comes from `processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy`.
- A linear fit of TEMP against Z recovers each realization's gradient (max difference from the csv 2e-10 C/m) and a surface temperature of 11.0000 C.
- The 96 files are all different, matching 96 distinct gradients (0.0250-0.0349 C/m).
- TEMP ranges from 56.8 to 165.3 C over all files.
- PORO/PERMX files were not modified (dates 2026-09-04 / 2026-10-09).
- **Superseded 2026-10-17:** these TEMP files were replaced by TEMP from TEMPERATURE.GSG (`03_results/2026-10-17_temperature_from_gsg/`).
