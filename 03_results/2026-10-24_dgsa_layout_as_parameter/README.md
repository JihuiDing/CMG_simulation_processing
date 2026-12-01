# DGSA with the layout as a parameter (DGSA_select_params2)

Question (human, 2026-10-24): can S01-S04 be added as a parameter and its sensitivity checked?

## Method
- Stacked table: one row per simulation (parameter set x layout), 797 rows, scalar raw response (NPV or dFST_max of that run), k-medoids k = 3 (DGSA package settings).
- Layout is categorical. The package's quantile L1 on codes 1-4 depends on the arbitrary code order (dFST: 4.05-7.80), so the layout is scored by the total-variation distance of the layout shares per cluster (order-free).
- Each parameter set appears in 4 layouts, so the rows are not independent. The package's row-wise bootstrap ignores that. `layout_block_null.py` uses a permutation null that moves whole parameter sets (22 parameters) or shuffles layouts within a set (layout).
- `layout_as_parameter.py`: first stacked run (row-wise bootstrap, code-order check) and a separate DGSA per layout (scalar response of that layout, 1000 draws).

## Results (block-permutation scores)
| | NPV | dFST_max |
|---|---|---|
| 1 | Temp_grad 3.56 | layout 6.99 |
| 2 | P_mean 3.41 | P_mean 2.56 |
| 3 | layout 2.65 | THEXPCOEF 2.18 |
| 4 | THEXPCOEF 0.80 | PR 1.38 |
| 5 | AC 0.74 | Temp_grad 1.03 |

- The row-wise bootstrap inflates the NPV scores about 1.6x (THEXPCOEF 1.28, AC 1.20, SH 1.11 would wrongly pass 1). For NPV, one parameter set gives similar values in every layout, so its copies fall in the same cluster. For dFST the clusters split by layout and the inflation is small.
- dFST: layout dominates. Cluster medians are 0.063 / 0.034 (mostly S01/S02) vs 0.008 (S03/S04: 379 of 420 rows).
- Per-layout dFST DGSA: THEXPCOEF S01 1.99, S02 1.63, S03 0.62, S04 0.81. PR 1.27, 1.08, 1.67, 1.77. So thermal expansion acts where the cold front reaches the fault (S01/S02) and PR where the maximum sits in the overburden (S03/S04), as in 03_results/2026-10-24_dgsa_dfst_poisson/.
- Per-layout NPV DGSA: Temp_grad and P_mean are > 2 in every layout; nothing else > 1.

## Notes
- The stacked DGSA answers "what controls the response of one run, including the layout choice". The 4-column DGSA answers "what controls the response pattern across the layouts". Both are valid; they are different questions.

## Variance split, layout x parameter set (197 complete sets, two-way decomposition)
| | layout | parameter set | interaction | best layout per set |
|---|---|---|---|---|
| NPV | 0.12 | 0.79 | 0.09 | S02 57 %, S03 43 % (max NPV) |
| dFST_max | 0.52 | 0.18 | 0.30 | S03 76 %, S04 18 % (min dFST) |
- NPV layout mean / P10 (MM$): S01 85 / -88, S02 102 / -95, S03 137 / 49, S04 28 / -166. S02 wins more often, S03 is the robust choice.
- dFST_max layout mean: S01 0.043, S02 0.050, S03 0.0085, S04 0.010.

## Is the placement problem well posed? (supporting numbers)
- Parameter sets needed so that 2 standard errors of the paired layout difference stay below the mean difference: NPV S02-S03 15 (others 2-5); dFST S01-S02 27, S03-S04 30 (others 2-3). With 10 random sets the right winner is found in 97 % (NPV S02-S03) and 89 % (dFST S03-S04) of draws.
- Runs at >= 97 % of the 3 x 10,000 m3/d rate cap for 30 years: S01 56 %, S02 56 %, S03 78 %, S04 55 %. In those runs the placement acts on NPV only through thermal breakthrough and well length (plateau).
- Max FST median 0.42 in every layout (max 0.47-0.48; one run 0.597, case 288 S02); 1 run >= 0.55. Placement moves dFST but the 0.6 limit is rarely approached.
- S03 has the best mean NPV (137 MM$) and the lowest mean dFST (0.0085): among the 4 layouts there is no trade-off.
