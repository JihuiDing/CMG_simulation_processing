# Recovering PORO / PERMX of realization 122 from the GSG files (2026-10-16, Claude)

## Why 122 has no FINIT
The Intersect run aborted with an MPI error (`MPI_Allgatherv ... Message truncated`, `JD_GEOTHERMAL_122.RTEMSG`). This is a failure of the 16-process parallel run, not of the model inputs.
132, 186 and 207 have the same set of files (no FINIT/F0000/h5); their cause was not checked.

## GSG files (Petrel -> Intersect property input)
Each realization folder has `*_POROSITY.GSG`, `*_PERM_I/J/K.GSG` and `*_TEMPERATURE.GSG`.
- Layout: a binary header (`GSG000_b`, `PetrelForIx`, `PROP`, property name), then int32 401741 (the active cell count), then 401741 little-endian float32 values, then a short trailer (`CASE_PROPS`, name).
- The values are in FINIT active-cell order, so they are placed in the grid with ACTID.

Validated on 121:
- `POROSITY.GSG` = FINIT PORO and `PERM_I.GSG` = FINIT PERMX, cell for cell, to within 5e-8 relative (float32 vs the 8 digits written in FINIT).
- PERM_J and PERM_K are identical to PERM_I.
- 121 rebuilt from its GSG through the pipeline (generate_full_properties, reverse_j, CMG_format_compress) matches the existing 121 files to within 1e-7 relative, with the same active cells.

## 122
- ACTID is identical in 9 realizations sampled across 112-211 (fixed grid geometry), so 112's ACTID is used.
- Decoded 122: 401741 values; layers 1-4 and 21-23 have PORO 0.001 and PERMX 1e-5, as in the other realizations.
- Check that the values belong to 122: over the 96 extracted realizations, reservoir mean PORO = 1.0021 * P_mean - 0.00074 (residual std 0.0012).
  - 122's P_mean of 0.11158 predicts 0.11107.
  - The GSG gives 0.11138 (+0.2 residual std).
- The PORO/PERMX files for 122 were built in a scratch folder only. They are not in `processed/pre_properties/`.

## Temperature in the GSG
`TEMPERATURE.GSG` is not the F0000 TEMP. It equals Temp_grad * Z + 11.000 C exactly, with each realization's own Temp_grad:
- 121: 0.032412
- 122: 0.026516
- 150: 0.025873
- max residual 2e-5 C, with Z from `JD_geothermal_coor&fault&dip.npy`

So Petrel's temperature input already followed the sampled gradient and the same equation as `pre_generate_temperature.py`. It was the Intersect initial state (F0000) that came out identical for all realizations.

## Follow-up 2026-10-17: module, notebook, and 132 / 186 / 207
- Implemented as `02_code/src/pre_extract_properties_from_gsg.py` and `02_code/notebooks/pre2_extract_rels_from_gsg_Vienna.ipynb`.
- Notebook step 1 run on 121, 122, 132, 186 and 207 in a scratch folder:
  - all extract;
  - 121 matches its FINIT-based files to within 1e-7;
  - reservoir mean PORO vs prediction from P_mean: 122 +0.2, 132 -0.1, 186 +0.3, 207 +0.4 residual std.
- So all four failed realizations can be recovered. They are not added to `processed/pre_properties/` (human decision pending).

## Follow-up 2026-10-17: the four realizations added to processed/pre_properties
The human extracted 122, 132, 186 and 207 with the GSG notebook (PORO, PERMX, TEMP) and regenerated the file list (300 names, 100 realizations).
Check:
- PORO/PERMX are byte-identical to the scratch test run.
- Every file equals its GSG values placed with ACTID (independent j reversal), with inactive cells 0 and 401,741 non-zero values.
  - Exception: 207 PORO has 2 cells off by <= 1e-8. `CMG_format_compress` merged three neighbouring values within its `np.isclose` default atol, the known quirk.
- Overburden/underburden: PORO 0.001, PERMX 1e-5.
- Reservoir mean PORO is within 0.4 residual std of the P_mean prediction.
- TEMP is within 1.6e-5 C of Temp_grad * Z + 11.
Decision to use all 100 realizations: `00_project/DECISIONS.md`, 2026-10-17.
