# LHS seed for DGSA_select_params3 (ensemble 261027) (2026-10-27)

Question (human): do the CMG parameters sampled in `pre3_generate_sim_files_Vienna.ipynb` Step 2 correlate with the Petrel parameters, and which seed minimises the correlations?

Setup as in pre3: `qmc.LatinHypercube(d=13, seed).random(200)`, row i paired with the i-th realization of `261027_realization_property_filenames.csv` in sorted order (542-741), so the Petrel parameters of each row are fixed and only the seed changes the pairing. Spearman between the 13 CMG parameters and the 7 continuous Petrel parameters (Temp_grad, P_std, P_mean, AC, PV, PMax, AZ; Zmin/Zmax are not sampled in 261027), and among the CMG parameters. Seeds 1-20,000. Script `seed_scan.py` (read-only on the data; 9 min), all seeds in `seed_scan.csv`.

Scale: for 200 independent samples one Spearman has a std of about 1/sqrt(199) = 0.071, and the maximum over the 91 CMG x Petrel pairs is typically 0.19 (median over seeds; 1st-99th percentile 0.139-0.273). Petrel-internal max |rho| is 0.136 (PV-AZ), fixed by the ensemble.

## Results
The current file `DGSA_select_params3_sampled_params_seed968.csv` is the seed-968 draw (ranks checked), paired in sorted order.

| seed | max abs rho, CMG x Petrel | with P_mean | with Temp_grad | CMG x CMG | all pairs |
|---|---|---|---|---|---|
| 968 (current) | 0.132 | 0.128 (Sv) | 0.056 | **0.197** | 0.197 |
| **6573** (recommended) | **0.120** | 0.108 | 0.113 | **0.133** | **0.133** |
| 8044 | 0.136 | 0.093 | 0.106 | 0.126 | 0.136 |
| 13886 | 0.145 | 0.090 | 0.099 | 0.144 | 0.145 |

- 968 is already good on CMG x Petrel (better than 99 % of seeds) but has a CMG-CMG pair at 0.197 and Sv-P_mean at -0.13.
- 6573 has the lowest maximum over all pairs of the 20,000 seeds (0.133, no other seed below 0.136) and the third-lowest CMG x Petrel maximum (0.120; the lowest, 16257, has 0.109 but CMG-CMG 0.188). Its largest P_mean correlation is 0.108 (KVKH 0.09, THCOND 0.11).
- 8044 or 13886 if the P_mean and Temp_grad correlations matter more than the rest (both <= 0.11), at a slightly larger overall maximum.
- All of these are within chance (< 2 std of one coefficient); the gain over 968 is modest.

Per-pair tables: `seed968_spearman_cmg_x_petrel.csv`, `seed6573_spearman_cmg_x_petrel.csv`.

## Seeds with the least correlation of the key DGSA parameters (2026-10-27, `seed_scan_key_params.py`, `seed_scan_key_params.csv`)
Same seeds 1-20,000. `max_key` = largest of: max |rho| of any CMG parameter with P_mean, with Temp_grad, and of THEXPCOEF with any other parameter (Petrel or CMG). `max_all` = max over all CMG x Petrel and CMG x CMG pairs.

| seed | max_key | P_mean | Temp_grad | THEXPCOEF | max_all | note |
|---|---|---|---|---|---|---|
| 160 | 0.083 | 0.074 | 0.083 | 0.082 | 0.199 | lowest max_key |
| 3369 | 0.084 | 0.067 | 0.084 | 0.077 | 0.164 | lowest max_key with max_all < 0.17 |
| 7306 | 0.099 | 0.059 | 0.099 | 0.094 | 0.157 | |
| 6573 | 0.116 | 0.108 | 0.113 | 0.116 | 0.133 | lowest max_all of all seeds |
| 8044 | 0.126 | 0.093 | 0.106 | 0.126 | 0.136 | |
| 968 (current) | 0.176 | 0.128 | 0.056 | 0.176 | 0.197 | THEXPCOEF 0.176 with another CMG parameter (<= 0.11 with Petrel) |

The key parameters and the overall maximum pull against each other: seeds below 0.09 on the key parameters have another pair at 0.16-0.20, about what a typical seed has. Recommendation: 3369 if the key parameters matter most (all three <= 0.084, others <= 0.164); 6573 for the most even design.
