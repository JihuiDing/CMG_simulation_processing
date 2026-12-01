# Stacked DGSA with the layout as a parameter: coding and block permutation (2026-10-27)

Question (human): how to code the layout properly, and how to run the block-permutation test with the DGSA repo (raw/DGSA-main).

## Layout coding
- Integer codes 1-4 are not valid: the package's quantile L1 treats the column as a number, so the score depends on the arbitrary code order (dFST: 4.05-7.80 over code orders, `2026-10-24_dgsa_layout_as_parameter/`).
- One-hot coding works inside the package: one 0/1 column per layout (`layout_S01` ... `layout_S04`). The quantile L1 of a 0/1 column is proportional to |share of that layout in the cluster - overall share|, so it is order-free. It gives one score per layout ("does the response separate S04 from the rest"); the overall layout effect is the largest of the four.
- Physical descriptors (injector distance to fault1, well spacing) are continuous but take only 2-4 values over 4 layouts and are confounded (S01/S02 and S03/S04 share the injectors). Use them for interpretation, not as DGSA parameters, until the GA layouts give many distinct values.

## Block permutation
The package's null draws n_k rows at random from all rows (independent rows). Each parameter set appears in 4 layouts, so its copies share all 22 sampled parameters. `02_code/src/dgsa_block_permutation.py` permutes each column at the level it was randomized, with the clusters fixed:
- sampled parameters: whole parameter sets are permuted (the 4 copies move together);
- layout indicators: shuffled among the rows of each set (every set keeps its layouts).

Score = observed L1 / alpha quantile of the null, per cluster, mean over clusters, as in the package. Output has the package's `single_l1norm` structure, so `dgsa.visualization.single_pareto.single_pareto_standardized({'single_l1norm': result}, names)` and, with `sensitivity_at_alphas`, `single_pareto_ci` plot it directly. Where the permutation cannot change the distance (no spread in the null), the cluster's score is 0. Tests: `02_code/tests/test_dgsa_block_permutation.py`.

Usage (see `run_stacked_dgsa.py`):
```python
from dgsa_block_permutation import block_permutation_sensitivity, infer_groups, one_hot, sensitivity_at_alphas
keep = df_responses.notna().all(axis=1)                       # drop unfinished runs from both files
df_parameters, df_responses = df_parameters[keep].reset_index(drop=True), df_responses[keep].reset_index(drop=True)
lay = one_hot(df_parameters.pop('layout').map({1: 'S01', 2: 'S02', 3: 'S03', 4: 'S04'}))
df_parameters = pd.concat([df_parameters, lay], axis=1)
X = df_parameters.to_numpy(float); names = df_parameters.columns.tolist()
within = [names.index(c) for c in lay.columns]
groups = infer_groups(X, within_cols=within)                  # parameter-set id per row
clustering = kmedoids(euclidean_distances(y), 3, 5, 50, 100)  # as in the package notebook
res = block_permutation_sensitivity(X, clustering, groups, within_cols=within, alpha=0.95, n_draws=2000, random_seed=100)
low, mid, high = sensitivity_at_alphas(res, (0.91, 0.95, 0.99))
```

## Results, params2 (797 runs, 200 sets, k = 3, seed 100, 2000 draws)
Block-permutation score (0.99-0.91 range) vs the package's row-wise null. Full table `stacked_dgsa_sensitivity.csv`.

| | NPV | | I_ΔFST | | NPV + I_ΔFST (MinMax) | |
|---|---|---|---|---|---|---|
| | block | row-wise | block | row-wise | block | row-wise |
| Temp_grad | **3.63** (2.89-4.11) | 5.78 | <0.8 | | 0.83 | 0.93 |
| P_mean | **3.41** (2.72-3.83) | 5.43 | **2.40** (1.86-2.70) | 2.01 | **4.90** (3.92-5.59) | 5.54 |
| THEXPCOEF | 0.79 | 1.28 | **2.53** (1.99-2.87) | 2.42 | 0.74 | 0.83 |
| PR | <0.6 | | **1.42** (1.08-1.61) | 1.25 | 0.76 | 0.73 |
| AC | 0.73 | 1.23 | <0.8 | | 0.84 | 0.88 |
| SH | 0.67 | 1.08 | <0.8 | | 0.78 | 0.88 |
| layout_S01 | 0.47 | 0.33 | **4.85** | 4.85 | **3.66** | 3.93 |
| layout_S02 | 1.01 (0.83-1.42) | 0.75 | **5.87** | 5.88 | **4.17** | 4.14 |
| layout_S03 | **2.32** | 1.66 | **5.28** | 5.28 | **6.00** | 5.53 |
| layout_S04 | **3.21** | 2.17 | **5.24** | 5.24 | **4.55** | 4.25 |

- NPV: the row-wise null inflates the sampled parameters about 1.6x (THEXPCOEF, AC, SH would wrongly pass 1) and deflates the layout indicators about 1.5x. The copies of a set have similar NPV and fall in the same cluster; the row-wise null ignores that. Layout effect on NPV is S04 (low) and S03 (high); S01 and S02 are not separated from the mean.
- I_ΔFST: layout dominates (all four > 4.8); THEXPCOEF, P_mean, PR follow, as in the 4-column DGSA. Here the two nulls nearly agree because the clusters split by layout, so the copies of a set are spread over clusters.
- Joint NPV + I_ΔFST: layout and P_mean only; nothing else reaches 1.

## Figures
Drawn with the package's `single_pareto_standardized` from the block-permutation results (alpha 0.95), labels as in the human's I_ΔFST chart: `pareto_npv_and_I_dFST.png` (NPV and I_ΔFST clustered together, MinMax-scaled), `pareto_npv.png`, `pareto_I_dFST.png`. The module's result now reports `sensitivity_method = 'l1norm'` (with `null_method = 'block permutation'`), because the package's plot only draws results with that method name. The plots need `cmcrameri` (a DGSA-main dependency), installed with `pip install --user cmcrameri` on 2026-10-27.

## Update (2026-10-27): one layout score, z-scored joint response
Requested by the human: NPV + I_ΔFST clustered on z-scores (StandardScaler) instead of MinMax; NPV alone and I_ΔFST alone on raw responses (unchanged); the four layout indicators combined into one `layout` score. This supersedes the joint column of the results table above and the per-layout figures.

Combination (`combine_columns` in `dgsa_block_permutation.py`): the observed L1 distances of the four 0/1 columns are summed, and so are their null distances in every permutation draw (the four columns share each draw). For one-hot columns that sum measures how far a cluster's layout mix is from the overall mix, so it is one order-free layout score, tested against the same within-set shuffle.

| | NPV (raw) | I_ΔFST (raw) | NPV + I_ΔFST (z-score) |
|---|---|---|---|
| layout | **2.46** (2.00-2.76) | **7.18** (6.04-7.95) | **6.48** (5.48-7.25) |
| P_mean | **3.41** | **2.40** | **5.04** (4.01-5.72) |
| Temp_grad | **3.63** | 0.71 | 0.80 |
| THEXPCOEF | 0.79 | **2.53** | 0.74 |
| PR | <0.6 | **1.42** | <0.6 |
| AC | 0.73 | 0.68 | 0.997 (0.77-1.12) |

- Joint clusters 165 / 314 / 318. Only layout and porosity mean are clearly sensitive. AC is at the line (0.997, CI 0.77-1.12): borderline, not significant.
- The joint clusters keep only what the two responses share: layout and porosity mean (both strong for NPV and for I_ΔFST). The drivers of only one response drop below 1: Temp_grad (NPV only) and THEXPCOEF / PR (I_ΔFST only). With z-scores both responses get equal weight, so neither response's own drivers dominate the clusters.
- Figures redrawn: `pareto_npv_and_I_dFST.png` (z-score), `pareto_npv.png`, `pareto_I_dFST.png`, each with one "well layout" bar.

## Joint run with more clusters (2026-10-27)
Why the joint run differs from the separate runs: with 3 clusters on two loosely related responses (corr 0.26), the clusters are one poor-rock cluster (NPV's first split, porosity mean) and the good rock split by layout group (I_ΔFST's first split). The second splits (Temp_grad for NPV; THEXPCOEF within S01/S02 for I_ΔFST) fall inside clusters. `run_joint_n_clusters.py` reruns the joint z-score DGSA for k = 3-8 (block permutation, one layout score, 2000 draws); table `joint_n_clusters_sensitivity.csv`, figures `pareto_npv_and_I_dFST_k<k>.png`.

| k | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|
| silhouette | 0.56 | 0.48 | 0.46 | 0.45 | 0.43 | 0.44 |
| smallest / largest cluster | 165 / 318 | 146 / 309 | 144 / 180 | 93 / 180 | 87 / 164 | 68 / 127 |
| layout | **6.48** | **5.48** | **5.08** | **4.70** | **4.46** | **4.10** |
| P_mean | **5.04** | **3.51** | **2.90** | **2.75** | **2.63** | **2.33** |
| Temp_grad | 0.80 | **3.07** | **3.68** | **3.30** | **2.69** | **2.92** |
| THEXPCOEF | 0.74 | 0.89 | **1.14** | **1.31** | 0.93 | **1.24** |
| AC | 1.00 | 0.79 | 0.67 | 0.63 | 0.68 | 0.69 |
| PR | 0.51 | 0.65 | 0.61 | 0.75 | 0.68 | 0.89 |

- Temp_grad returns from k = 4 on and stays at 2.7-3.7: the NPV split by temperature gradient gets its own cluster.
- THEXPCOEF hovers around the line from k = 5 (0.93-1.31): borderline in the joint run, clearly sensitive only for I_ΔFST alone.
- PR stays below 1 at every k (0.51-0.89), AC's 1.00 at k = 3 does not persist.
- Layout and P_mean fall with k but stay first and second: they separate the coarse groups, and finer clusters add splits that they do not drive.
- Silhouette is highest at k = 3 (the clearest partition) and flat from k = 5. Recommended for the joint run: k = 5 or 6 (clusters of 93-180 runs), reporting layout, P_mean and Temp_grad as sensitive and THEXPCOEF as borderline.
