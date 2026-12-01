# Check of the extracted properties of realizations 542-641 (V4 trend map) (2026-10-27)

Question (human): are the PORO/PERMX/TEMP files of the 100 new Petrel realizations (542-641, extracted from GSG with `pre2_extract_rels_from_gsg_Vienna.ipynb` on 2026-10-27, 12:55-15:50) correct and consistent with the V4 porosity trend map (`2026-10-26_surface_tradeoff/261026_surface_V4_asymmetric_damage_zones_points`)? Would the extraction be faster on Sherlock?

Script `verify_542_641.py` (read-only on the data; 16 processes, 103 s), per-realization table `verify_542_641.csv`.

## Checks and results
- Completeness: 300 files in `processed/pre_properties/` (3 per realization); extraction log `261027_realization_property_gsg_extract_log.txt`: 100 extracted, 0 failed.
- ACTID: the FINIT of 542 and 641 has the same ACTID as 112 (401,741 active cells), so the notebook's ACTID source is valid for this ensemble.
- File integrity: no NUL bytes; strict parse (every token `N*value` or `value`), exactly 792,856 values in every file.
- Values vs GSG (placed by ACTID with the CMG j reversal): TEMP identical; PORO and PERMX equal within 1e-8 absolute. The only differences come from `CMG_format_compress` merging values within its `np.isclose` default atol 1e-8 (TODO low priority):
  - 27 active cells in 4 realizations have GSG porosity 0 < phi < 1e-8 and are written as 0 (permeability there 1e-5 md, the floor). Same kind of zero-porosity active cells as case 6 / realization 117.
  - PERMX near the 1e-5 md floor: neighbouring values such as 1.0000e-5 and 1.0057e-5 merged (max relative difference 5.7e-4). Negligible.
- Inactive cells 0 in every file; active PERMX and TEMP > 0.
- TEMP = Temp_grad x depth + 11.00 C exactly (residual < 1e-5 C); Temp_grad 25.3-34.9 C/km.
- log10 k vs phi: slope 56-81, intercept -4.5 to -4.9 (r ~0.97), as in the 261020 ensemble (242: -4.61 + 74.2 phi; 392: -4.75 + 57.8 phi). Mean porosity 0.047-0.094.
- Trend map: correlation of the reservoir column-mean porosity (layers 5-20) with V4 is 0.79-0.96 (median 0.91), with the original surface 0.22-0.57. The 261020 realizations (original surface) show the reverse: 0.87-0.96 with the original, 0.36-0.50 with V4. Realization 542 by distance to fault1 (0-300 / 300-600 / 600-1000 / 1000-2000 / 2000-5000 m): 0.090 / 0.082 / 0.071 / 0.062 / 0.072, the V4 damage-zone shape (V4 trend 0.120 / 0.113 / 0.104 / 0.097 / 0.105); fault0 zone weaker (0.082 near vs 0.069 far).

## Against the sampled parameters (`raw/from_Petrel/261027_realization_sampled_parameters.csv`, added 2026-10-27)
- Ensemble `JD_geothermal_v5/261027`: 200 realizations 542-741 (LOOP 1-200), 7 continuous parameters (Temp_grad, P_std, P_mean, AC, PV, PMax, AZ) plus LOOP. **Zmin and Zmax are no longer sampled** (in 261020 they were). Ranges equal 261020's; every parameter has 19-21 realizations per tenth of its range (Latin hypercube), max |Spearman| between parameters 0.136 (PV-AZ).
- 12 realizations `None` (Intersect run failed, no FINIT): 567, 581, 608, 624, 628, 630 (extracted here) and 646, 651, 655, 676, 684, 687. The six extracted ones look like the others (porosity vs P_mean residual -1.5 to +1.4 std, V4 correlation 0.84-0.93), so they can be used as decided on 2026-10-17 (pass them in `allowed_not_complete`).
- Temp_grad: the TEMP gradient equals the sampled value in every realization (max difference 3e-11 C/m), intercept 11 C.
- P_mean: mean active porosity = 0.690 P_mean (Spearman 0.997, residual std 0.0009, largest 3.5 std at 622); 261020 gave 0.683 P_mean. The porosity std follows P_mean (Spearman 0.99) more than P_std (0.20).
- PV (vertical range) controls how closely the reservoir column mean follows V4 (Spearman -0.88); AC, PMax, AZ do not (|rho| <= 0.09). Explained below: it is an effect of the vertical averaging, not of the trend.

## Explanations (script `explain_542_641.py`, tables `explain_542_641.csv`, `explain_horizontal_542_641.csv`)
Parameter meanings from the DGSA chart labels (`2026-10-24_dgsa_raw_npv_dfst_check/`): PMax = major horizontal range (m), AC = minor/major range ratio, AZ = major-range azimuth (deg), PV = vertical range (m). Cells 48.8 x 49.9 m, reservoir layers 11.4 m thick.
- **0.69 = share of active cells in the reservoir.** The active grid has 17,467 cells in each of the 23 layers. Reservoir layers 5-20 have a mean porosity of 0.98-1.00 P_mean; layers 1-4 and 21-23 (over-/underburden) are active with porosity about 0.01 P_mean. 16/23 = 0.696. P_mean is honoured in the reservoir (layers 5-20: 0.989 P_mean).
- **622 is a sampling fluctuation of the random field, not an extraction error.** Its mean is 3.5 residual std below the line (all-cell 0.0638 vs 0.0670 expected; about 5 % low in the reservoir). The size of the residual grows with the correlation ranges, because longer ranges leave fewer independent patches to average over the field (Spearman |resid| with PMax +0.33, P_std +0.27, PV +0.24); 622 has PMax 4,873 m (95th percentile), P_std 70th, PV 66th. The five largest residuals all have PMax 3,100-4,900 m and PV 71-98 m. (All five are negative; not explained.)
- **Why only PV changes the fit to V4.** The fit was measured on the column mean of 16 layers. Each single layer follows V4 equally (layer 7/12/17 correlation about 0.70, |rho| <= 0.15 with every variogram parameter). PV sets how alike neighbouring layers are (lag-1 layer correlation 0.48-0.91, Spearman with PV +0.97): with PV about 10 m (one layer) the 16 layers are nearly independent and their noise averages out in the column mean; with PV about 100 m (9 layers) the noise moves together and does not. The horizontal parameters change the shape, size and orientation of the random patches, not their variance, so the correlation with a smooth trend does not change.
- **The horizontal variogram parameters do reach the realizations** (open question since 2026-10-09). Residual of layer 12 after removing V4, 1/e correlation length: along AZ median 1,115 m, Spearman with PMax +0.79; across median 443 m, with PMax x AC +0.89; across/along ratio with AC +0.83; long axis within a median 3 deg of AZ (45 deg if random). PV reaches them too (vertical correlation above).
- Only 542-641 are extracted; the folders of 642-741 are in `raw/pre_Petrel_realizations/`.
- Code: `post_dgsa_inputs.PETREL_PARAMETERS` lists Zmin and Zmax, so the DGSA table of a batch built on this ensemble needs its parameter list changed. `merge_petrel_and_sampled_parameters` takes the columns from the csv and needs no change.

Table `sampled_vs_extracted_542_641.csv` (porosity mean/std/median per realization with the sampled parameters).

## Run time and Sherlock
Realization 600 timed step by step: GSG read over Z: 1.2 s, full arrays < 0.1 s, `CMG_format_compress` with writes to a local disk 104 s, i.e. the ~105 s per realization of the notebook. The extraction is CPU-bound in the pure-Python compress loop (one `np.isclose` call per cell, 3 x 792,856 cells), not by Z: I/O.
- Sherlock, one job, serial: about the same 3 h (one core is not faster).
- Sherlock job array or a multi-core job (one realization per task/process): a few minutes plus queue wait; it also writes on Oak directly instead of over the Z: mount (NUL-block risk, FACTS).
- Vectorizing `CMG_format_compress` would bring a realization to about a second on any machine, which makes the Sherlock job unnecessary for this step. It must reproduce the current output (runs compared with their first value, atol 1e-8) or the change must be recorded as a methodology change.

## Second batch: realizations 642-741 (2026-10-27)
Extracted by the human with the same notebook (log: 100 extracted, 0 failed). `verify_542_641.py` now takes the range: `python verify_542_641.py 642 741` (93 s), table `verify_642_741.csv`.
- All checks pass, as for 542-641: 300 files, no NUL bytes, 792,856 values each, ACTID of 642 and 741 equals 112, TEMP identical to the GSG, PORO/PERMX within the compress atol 1e-8 (3 active cells in 734 with GSG porosity < 1e-8 written as 0; PERMX near the 1e-5 md floor merged, max relative 8e-4), inactive cells 0.
- Sampled parameters: TEMP gradient = Temp_grad (max difference 3e-11 C/m), intercept 11 C; mean porosity = 0.696 P_mean (Spearman 0.999), largest residual 3.0 std (653).
- V4: correlation 0.83-0.96 (original surface 0.22-0.47); Spearman(PV, corr_V4) -0.88, as in the first batch.
- None realizations 646, 651, 655, 676, 684, 687 (no FINIT): residual -0.9 to +1.2 std, V4 correlation 0.87-0.96, like the others.
- The two batches do not differ (Mann-Whitney p 0.15-0.89 for the V4 and original correlations, poro-perm slope and intercept, max porosity and permeability). All 200: mean porosity = 0.692 P_mean, largest residual 3.8 std (622).
