# Check of the human's raw-response DGSA charts, NPV and dFST_max, all layouts (DGSA_select_params2)

Question (human, 2026-10-24): are the two DGSA charts (raw responses) correct?

## Files
- `check_raw_npv_dfst.py` -> `raw_npv_dfst_check.csv`: DGSA package of raw/DGSA-main with the human's settings (Euclidean distance on raw npv_MMusd_L* or dFST_max_L*, k-medoids k = 3, n_rep 5, seed 100, 3000 draws, mean over clusters, alpha 0.95 / 0.91 / 0.99), plus 5 bootstrap seeds, k = 2 / 4 / 5 and the mean Spearman over the layouts.
- `subsample_dgsa.py` -> `subsample_dgsa.csv`: 30 random 80 % subsets (157 of 197 sets), reclustered, 1000 draws.

## Results
- Both charts reproduced exactly (197 complete parameter sets; all 22 values and the order match).
  - NPV: P_mean 3.27, Temp_grad 2.75, all others < 0.8.
  - dFST_max: P_mean 3.03, THEXPCOEF 1.49, PR 1.24, Temp_grad 1.14, THCOND 0.94, AC 0.92.
- Labels follow the columns. The order implies AC = "major range/minor range", PV = "vertical range", PMax = "major range", AZ = "major azimuth". AC is sampled 0.20-0.50, so it reads as minor/major rather than major/minor (wording to confirm).
- Stability:
  - Bootstrap seeds change the values by <= 0.06.
  - NPV top 2 stay above 2 for k = 3-5; Temp_grad drops to 1.08 at k = 2.
  - Over the 80 % subsets, NPV: only P_mean and Temp_grad are ever >= 1 (both in 100 % of the subsets).
  - Over the 80 % subsets, dFST: P_mean and THEXPCOEF are >= 1 in 100 %, PR in 83 % (median 1.10), Temp_grad in 73 % (1.09), AC 13 %, THCOND 17 %.
- The chart bars come from alpha 0.91 / 0.99, so they show the effect of the threshold choice, not sampling uncertainty.

## Interpretation
- NPV: porosity (flow capacity) and temperature gradient (heat content per m3 produced) are the two physical controls; nothing else is distinguishable from noise.
- dFST: P_mean and THEXPCOEF are firm. PR and Temp_grad sit at the threshold (about 1.1): important but not certain with 197 sets. Temp_grad sets the reservoir temperature, hence the cooling dT against the 30 C injection, which drives the thermal stress. THCOND and AC are below 1 in most subsets.
