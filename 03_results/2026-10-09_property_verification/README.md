# Verification of extracted properties (2026-10-09, Claude)

## What was checked
All 288 files in `01_data/geothermal_Vienna/processed/pre_properties/` (96 realizations x PORO, PERMX, TEMP):
- 71 extracted in Sep 2026
- 25 extracted on 2026-10-09 by the updated `pre2_extract_rels_from_finit_Vienna.ipynb`

Each file was compared with an array rebuilt from the clean raw FINIT/F0000 in `raw/pre_Petrel_realizations/`.
The rebuild uses code independent of the pipeline: its own parser, j-reversal and N*value decompression.
Script: `02_code/scripts/qc_verify_extracted_properties.py`. Per-file results: `verify_pre_properties_vs_raw.csv`.

## Results
- All 288 files have 792,856 values, and all realizations have 401,741 active cells.
- 249 files match the raw data exactly. 39 differ by at most 1.0e-8 (all PORO or PERMX), in both old and new files.
  - The cause is `CMG_format_compress`. It detects repeated values with `np.isclose(..., rtol=1e-10)`, but NumPy's default `atol=1e-8` still applies.
  - So neighbouring values within 1e-8 are merged into one run, and values below 1e-8 are written as 0.
  - Example: 3 active cells (2 in 117, 1 in 151) have raw PORO of 5e-9 to 7e-9, which is written as 0.
  - This is pre-existing behaviour. It is negligible next to CMG's 4 significant digits.
- The 25 new realizations have PORO/PERMX ranges and means within the spread of the 71 old ones.
- **TEMP is identical in all 96 realizations.** All TEMP `.dat` files are byte-identical, and so are the raw F0000 files themselves.
  - The extraction is correct; Petrel exported the same initial-temperature file for every realization.
  - Yet `Temp_grad` varies per realization in `raw/from_Petrel/260904_realization_sampled_parameters.csv`.
  - The CMG template loads this file (`*TEMP *ALL` / `*include --TEMP_file--`), so the simulations do not see the sampled temperature gradient. This needs a human check of the Petrel workflow.

## TEMP vs depth (follow-up)
The shared TEMP field is not constant. It is an exact linear function of cell depth (the z of `processed/post_coor_fault/JD_geothermal_coor&fault.npy`), capped at 137 C:

    TEMP = 15.88 C + 31.50 C/km x depth,  capped at 137 C

- The fit residual is 0.000 C over 1949-3845 m.
- 33,001 active cells (8.2%), those deeper than about 3845 m, sit at the 137 C cap.
- The fixed gradient (0.0315 C/m) lies inside the range sampled in Petrel (`Temp_grad` 0.0250-0.0349 C/m), but it does not follow the per-realization value.
- Consistency check: TEMP and the coordinate file correlate at 0.9957 with the same j order, and at -0.39 with j reversed. So the stored coordinates use the same (CMG) j orientation as the property files.

## PORO / PERMX variation across realizations (follow-up)
- Layers 1-4 and 21-23 (122,269 cells, 30% of active cells) are identical in all 96 realizations: PORO = 0.001, PERMX = 1e-5 mD (non-reservoir).
- In reservoir layers 5-20 (279,472 cells), every cell varies across realizations. The median per-cell std is 0.026 for PORO and 0.84 for log10 PERMX.
- The realization mean is driven almost entirely by Petrel `P_mean`:
  - reservoir mean PORO ranges 0.065-0.135 and correlates with `P_mean` at r = 1.00;
  - mean log10 PERMX correlates at r = 0.99.
  - Correlation of the mean with the other parameters is |r| <= 0.13. `P_std` correlates with the PORO std at only r = 0.27.
- Spatial patterns are partly shared. The pairwise cell-by-cell correlation over layers 5-20 is about 0.5 in the median (range 0.37-0.94 for PORO, 0.34-0.89 for log10 PERMX), and removing layer means barely changes it. Possible causes are conditioning data or trends (not checked).
- How alike two realizations look does not depend on how different their AZ, AC, PV or LOOP values are (|r| <= 0.03). It is worth checking in Petrel that these variogram parameters actually reach the property modelling.
