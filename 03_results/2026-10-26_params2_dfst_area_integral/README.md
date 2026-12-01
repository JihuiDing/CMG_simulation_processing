# Area-integrated dFST on DGSA_select_params2: does it change the ranking and the sensitivity?

Question (human, 2026-10-26): check whether the metric I0 + I1 changes the layout ranking and the DGSA sensitivity relative to the max dFST.

## Metric
- Per fault: I_f = sum over fault cells in layers 2-22 of max(dFST, 0) x a, in km2. dFST <= 1e-4 counts as 0; a = V / (|nx| dx + |ny| dy + |nz| dz), with the cell size from sr3 `GRID/BLOCKSIZE`. The response is I0 + I1.
- dFST = FST(2060-01-01) - FST(2030-01-01). The runs have only these two grid outputs, and every max dFST of the csv is at 2060.
- Derivation and checks: 03_results/2026-10-24_dgsa_dfst_poisson/README.md (sections of 2026-10-26).

## Files
- `area_integral_batch.py` -> `params2_area_integral.csv`: all 797 usable runs. Read locally over Z:; 101 transient HDF5 read errors in the first pass, all recovered by two reruns of the missing cases.
- `compare_area_integral.py` -> `area_integral_dgsa.csv` (DGSA values and share of 30 random 80 % subsets >= 1), `params2_area_integral_joined.csv` (both metrics per run).

## Results
- Check: the max dFST recomputed for layers 2-22 equals the csv value within 5e-7 wherever the csv maximum is in layers 2-22. The csv maximum is in k1/k23 for fault0 in 32 % of runs, for fault1 never; fault1 sets the max over the faults, so excluding k1/k23 leaves the max dFST response and its DGSA unchanged.
- Agreement across runs: Spearman 0.94 (all runs), 0.74 (mean within layout).
- Layout means (max dFST / I, km2):

  | | max dFST | I0 + I1 (km2) |
  |---|---|---|
  | S01 | 0.043 | 0.0147 |
  | S02 | 0.050 | 0.0188 |
  | S03 | 0.0085 | 0.0018 |
  | S04 | 0.0101 | 0.0024 |

  Same order, S03 < S04 < S01 < S02; S01/S02 vs S03/S04 x5 (max) and x8 (I).
- Variance split, layout / set / interaction: max 0.52 / 0.18 / 0.30, I 0.72 / 0.11 / 0.16.
- Parameter sets needed to resolve a layout pair (2 SE < mean paired difference): S01-S02 27 (max) vs 4 (I); S03-S04 30 vs 27; other pairs 1-3.
- Best layout per set, max vs I: the same in 57 % of sets. Disagreements:
  - S03 vs S04: the pair order agrees in 62 % of sets, all other pairs 85-94 %.
  - 12 sets where the max picks S01/S02 but I picks S03/S04.
  - I never picks S01/S02.
- DGSA (package settings, raw responses of the 4 layouts, k = 3, 197 sets):

  | | max dFST | I0 + I1 |
  |---|---|---|
  | P_mean | 3.03 (1) | 2.59 (1) |
  | THEXPCOEF | 1.49 (2) | 2.25 (2) |
  | PR | 1.24 (3) | 1.43 (3) |
  | Temp_grad | 1.14 (4) | 1.00 (4) |
  | THCOND | 0.94 (5) | 0.59 (11) |
  | FTM0 | 0.55 (12) | 0.94 (5) |
  | HCAP | 0.41 (19) | 0.85 (6) |

- Share of 30 subsets >= 1, max / I: P_mean 1.00 / 1.00, THEXPCOEF 1.00 / 1.00, PR 0.77 / 0.93, Temp_grad 0.67 / 0.20, THCOND 0.10 / <0.07, FTM0 <0.07 / 0.17.
- Fault0's share of I0 + I1 (median): S01 0.01, S02 0.02, S03 0.21, S04 0.20. Median loaded area (both faults): S01 2.0, S02 2.6, S03 1.6, S04 1.4 km2.

## Interpretation
- The layout ranking by the mean is unchanged, and I separates the layouts more clearly with less layout x geology interaction. Fewer parameter sets are needed to rank them, except S03 vs S04, which stay close under both metrics (median S04/S03 ratio 1.19 max, 1.14 I).
- Sensitivity: the same top 3 in the same order. THEXPCOEF and PR become firmer, and Temp_grad drops to the threshold (above 1 in only 20 % of subsets). The changes below rank 4 (FTM0, HCAP, THCOND) are not significant in the subsets.

## Added 2026-10-26: project csv from the Sherlock job
- `0_DGSA_select_params2_dFST_area_integral_summary.csv` (sherlock_post_dFST_area_integral.py, job 49678723): 797 of 800 runs, no read errors; 317, 601, 746 skipped (not finished).
- It equals `params2_area_integral.csv` of this folder (separate code: own h5py reading, cell sizes per run) within 5e-8 relative for I0, I1, the sum, the loaded areas and the fault areas.
- Internal checks hold: sum = I0 + I1; mean over loaded x loaded area = I; loaded area <= fault area; I <= max dFST x loaded area; max FST of loaded cells <= max FST of the dFST csv. The largest loaded FST is case 288 (S02), 0.597, the same cell value as in the dFST csv.

## Added 2026-10-26: the human's DGSA chart on I_dFST (sum per layout, raw)
- Reproduced exactly with the DGSA package from the assembled `0_DGSA_select_params2_DGSA_params_responses.csv` (dFST_area_sum_km2_L*, 197 sets, k = 3, seed 100, 3000 draws): all 22 values and the order match. The AC label now reads minor range/major range.
- Variants:
  - Per-fault columns instead of the sum: same top 5 (P_mean 2.59, THEXPCOEF 2.23, PR 1.39, Temp_grad 0.97, FTM0 0.94).
  - log10 responses: P_mean 2.83, THEXPCOEF 2.19, Temp_grad 1.31, PR 1.30. Temp_grad sits at the threshold and depends on the scaling.
