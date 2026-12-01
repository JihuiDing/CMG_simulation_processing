# Stacked DGSA with the layout as a parameter: DGSA_select_params3 (2026-10-28)

Request (human): the same DGSA as on 2026-10-27 for params2 (`2026-10-27_dgsa_stacked_block_permutation/`), on params3 (ensemble 261027 on the V4 trend map, seed 3369, template v8). First run (08:02) on 793 runs without the 7 failed ones; **redone (15:25) on all 800 runs** after the porosity-floor reruns, and the outputs in this folder replaced (human request). The 793-run outputs are not kept; their values are in the tables below.

## Inputs
- 800 runs, 200 sets x 4 layouts, all usable. The 12 runs of realizations 557, 627, 734 (cases 16, 86, 193, 216, 286, 393, 416, 486, 593, 616, 686, 793) use the porosity of active cells floored at 1e-3; the other 788 the original files (`2026-10-28_params3_failed_cases/`, DECISIONS 2026-10-28).
- Human's post2 (NPV), dFST area integral (`--overwrite`, all 800) and post4 (15:11, `0_DGSA_select_params3_DGSA_params_responses.csv`, 200 x 33, responses npv + dFST_area_sum). `assemble_params3.py` (post4 Steps 1-2 as a script) wrote the first table; not rerun.
- `02_code/scripts/post_dgsa_stacked_layout_inputs.py DGSA_select_params3`: stacked `0_DGSA_select_params3_DGSA_stacked_parameters.csv` / `_responses.csv` (800 rows, no empty response).
- `run_stacked_dgsa.py`, `run_joint_n_clusters.py`: the 2026-10-27 scripts with the params3 files: one-hot layout combined into one score, block permutation, k-medoids k = 3 (seed 100), 2000 draws; NPV and I_ΔFST raw, joint on z-scores; k = 3-8 for the joint run (`joint.log`). `responses_by_layout.py` writes `responses_by_layout.txt`.

## Checks before the DGSA
- `2026-10-28_params3_failed_cases/check_floor_rerun_outputs.py`: 800/800 usable; the floored include in exactly the 12 runs; their profiles, NPV and I equal an independent re-extraction / recomputation from the new sr3; the other 788 NPV and I equal the previous values exactly.
- `check_params3_dgsa_csv.py` on the 15:11 table and the new stacked files: parameters = Petrel csv and case list, responses = summaries (max rel diff 4e-16), no empty response, stacked files = table. No problems.

## Results (block-permutation score, alpha 0.95; > 1 sensitive). Tables `stacked_dgsa_sensitivity.csv`, `joint_n_clusters_sensitivity.csv`
| | NPV | | | I_ΔFST | | | NPV + I_ΔFST (z, k = 3) | | |
|---|---|---|---|---|---|---|---|---|---|
| | params3, 800 | 793 | params2 | params3, 800 | 793 | params2 | params3, 800 | 793 | params2 |
| layout | **2.86** | 2.69 | 2.46 | **7.01** | 7.10 | 7.18 | **6.71** | 6.52 | 6.48 |
| P_mean | **3.48** | 3.39 | 3.41 | **1.52** | 1.23 | 2.40 | **5.28** | 4.95 | 5.04 |
| Temp_grad | **3.49** | 3.45 | 3.63 | 0.84 | 0.84 | 0.71 | 0.74 | 0.76 | 0.80 |
| THEXPCOEF | 0.44 | < 0.5 | 0.79 | **2.82** | 2.67 | 2.53 | 0.62 | 0.47 | 0.74 |
| PR | 0.54 | 0.53 | < 0.6 | **1.93** | 1.90 | 1.42 | 0.80 | 0.76 | < 0.6 |
| next largest | Sh 0.71 | Sh 0.71 | | SH_azi 0.99 | SH_azi 0.92 | | PRES_init 0.86 | PRES_init 0.70 | AC 1.00 |

Joint run, k = 3-8 (silhouette 0.57 at k = 3, 0.42-0.51 for k = 4-8):

| k | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|
| layout | 6.71 | 5.71 | 5.22 | 4.81 | 4.47 | 4.16 |
| P_mean | 5.28 | 3.89 | 2.87 | 2.44 | 2.74 | 2.68 |
| Temp_grad | 0.74 | 2.41 | 3.64 | 3.20 | 2.81 | 2.51 |
| THEXPCOEF | 0.62 | 0.55 | 0.65 | 1.14 | 1.06 | 0.96 |
| PR | 0.80 | 0.67 | 0.65 | 0.81 | 0.82 | 0.80 |

- Adding the 7 runs and the floor changes no conclusion. NPV is controlled by Temp_grad, P_mean and the layout; I_ΔFST by the layout, then THEXPCOEF, PR and P_mean; the joint run by the layout and P_mean, with Temp_grad from k = 4 and THEXPCOEF borderline (around 1 at k = 6-8).
- P_mean gains a little in every response (I_ΔFST 1.23 -> 1.52): the 7 added runs are among the tightest sets (low P_mean, low NPV), so the low end of P_mean is now fully represented. SH_azi for I_ΔFST is close to the line (0.99, CI 0.77-1.10).
- Compared with params2: P_mean matters less for I_ΔFST (1.52 vs 2.40), PR more (1.93 vs 1.42); AC (1.00 at k = 3 in params2) is not near the line.
- Figures: `pareto_npv.png`, `pareto_I_dFST.png`, `pareto_npv_and_I_dFST.png` (k = 3), `pareto_npv_and_I_dFST_k<k>.png`.

## The responses by layout: V4 creates the trade-off (`responses_by_layout.txt`)
| | NPV mean (MM$) | | I_ΔFST mean (km²) | |
|---|---|---|---|---|
| layout | params3 | params2 | params3 | params2 |
| S01 | **115** | 83 | 0.019 | 0.015 |
| S02 | 85 | 100 | 0.019 | 0.019 |
| S03 | 71 | **136** | **0.0013** | 0.0018 |
| S04 | 23 | 27 | 0.0032 | 0.0024 |

- Best-NPV layout per set (all 200 sets now complete): S02 123, S01 76, S03 1 (params2: S02 112, S03 84). Lowest-I_ΔFST layout: S03 182, S04 18. The best-NPV layout is also the lowest-I layout in 1 of 200 sets (params2: 63 of 197). With V4 the good rock is near fault1, so the layouts near fault1 (S01/S02) earn the most and load the fault most; S03 is no longer best in both.
- The DGSA does not show this directly: the layout score measures how much the layout changes each response, not whether the two responses rank the layouts differently.

## Caveat
The 12 runs of 557, 627, 734 use floored porosity (1e-3, 0.3-0.4 % of their active cells), the other realizations not. For the 6 runs that had also finished unfloored, the floor changed NPV by at most 1.1 % and I_ΔFST by 0-4 %, except case 216 (557, S02): I_ΔFST -46 % (0.0170 -> 0.0093 km²) (`2026-10-28_params3_failed_cases/floor_rerun_outputs_check.csv`). Investigated (`2026-10-28_params3_failed_cases/README.md`, "Why the floor changed I_ΔFST of case 216"): the unfloored run was the anomaly (8 timestep cuts, 18 zero-porosity cells; it cooled and depleted the reservoir about twice as much as every comparable run, energy-balance residual -2.3 sigma, which loaded fault1 field-wide); the floored run is in line with the batch, so the new value is the one to use. Other realizations have no active cells below 1e-4 in the median, up to 180 (562).
