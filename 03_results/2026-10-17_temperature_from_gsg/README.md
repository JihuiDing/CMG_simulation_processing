# TEMP extracted from the Petrel TEMPERATURE.GSG files (2026-10-17, Claude)

The human regenerated all 96 `*_TEMP.dat` files in `01_data/geothermal_Vienna/processed/pre_properties/` on 2026-10-17.
They used step 1 of `02_code/notebooks/pre2_extract_rels_from_gsg_Vienna.ipynb` with `gsg_property_map = {'TEMP': 'TEMPERATURE'}`, `skip_existing = False`, and the 96 realizations in use (122, 132, 186, 207 excluded).
The log is `processed/pre_property_file_names/261017_realization_property_gsg_extract_log.txt` (96 extracted, 0 failed).
Decision: `00_project/DECISIONS.md`, 2026-10-17.
These files replace the every-cell TEMP of 2026-10-10 (`03_results/2026-10-11_temperature_verification/`).

Checked with `02_code/scripts/qc_verify_temperature_gsg.py`. The script places values with ACTID and its own j reversal, independent of the pipeline. Per-file results are in `verify_TEMP_vs_GSG.csv`.
- All 96 files pass. Each has 792,856 values and no NUL bytes.
- Active cells: 401,741 non-zero values per file. They equal the realization's TEMPERATURE.GSG exactly (max difference 0), and Temp_grad * Z + 11 to within 1.6e-5 C (float32 precision).
- Inactive cells: all 0.
- The 96 files are all different (96 distinct gradients). Active-cell TEMP ranges from 59.7 to 165.3 C.
- PORO/PERMX were not modified (dates 2026-09-04 / 2026-10-09), and no files were written for 122/132/186/207.
