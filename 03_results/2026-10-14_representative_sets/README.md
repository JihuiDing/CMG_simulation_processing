# 2026-10-14 Representative parameter sets for the well-placement optimization (param_clustering)

Request (human): assemble a csv with all sampled parameters followed by NPV and the maximum delta CFS of fault 0 and fault 1 for each layout; cluster on NPV and delta CFS to find 20 representative sample sets for three cases (layout 1 only, layout 2 only, both). Goal: run the optimization on the 20 sets, then validate the optimized layouts on the whole ensemble.

> **Current selection: k-medoids on the objectives (section "Final method" at the end).** The sections before it describe the first version (k-means on 6 response columns), whose output files are now in `v1_kmeans_6features/`.

## Code and inputs

- v1: `02_code/src/post_representative_sets.py` (md5 `811bb4d15e43125a447cd8436541943e`), notebook `02_code/notebooks/post6_select_representative_sets.ipynb` (md5 `02de3d92cf0984e21620354caac22cce`), tests `02_code/tests/test_post_representative_sets.py` (3; all 50 tests pass).
- Inputs (all in `param_clustering_dat_files/`): `0_param_clustering_case_list.csv`, `0_param_clustering_npv_summary.csv` (written by the human 2026-10-14 15:45; equal to the check run of `03_results/2026-10-14_npv_vienna_assumptions/` on the 190 cases there, plus cases 79 and 175), `0_param_clustering_dCFS_summary.csv` (18:32; equal to the check run of `03_results/2026-10-14_delta_cfs/`), and `processed/pre_parameter_sampling/260904_sampled_parameters_master.csv` for the Petrel parameters (joined on `PORO_file`: one-to-one, the 25 shared columns identical as text).
- The notebook was executed end to end with the save folder redirected to a local scratch folder (22 s); its outputs are copied here (md5-verified). The official output in the dat folder has not been written.

## Method

- `0_param_clustering_params_responses.csv`: one row per parameter set (96): `param_id`, the Petrel parameters (`Parameter` = realization, Temp_grad, P_std, P_mean, AC, Zmin, Zmax, PV, PMax, AZ), the CMG parameters, property file names and derived stress columns (needed for the dat files), then per layout `case_L<l>`, `npv_MMusd_L<l>`, `dCFS_fault0_MPa_L<l>`, `dCFS_fault1_MPa_L<l>`, `note_L<l>`. No response is missing.
- Clustering per case: k-means with 20 clusters on the z-scored response columns of its layouts (3 columns for one layout, 6 for both; equal column weights, no log), seed 11, 100 restarts. Representative = the member closest to its cluster centre; weight = cluster size / 96.
- Representativeness: mean, std, P10, P50, P90 of every response (both layouts) from the representatives, weighted and unweighted, against the 96 sets; error / ensemble std. Baseline: 1000 random subsets of 20 (unweighted).

## Results

Representatives (`0_param_clustering_representatives_<case>.csv`; full rows, cluster, size, weight, members):

| case | representatives (param_id) | cluster sizes |
|---|---|---|
| layout1 | 8 9 15 19 25 27 36 39 42 50 53 54 57 60 65 70 77 83 86 96 | 1-11 |
| layout2 | 1 6 8 11 14 17 18 21 22 29 33 40 45 46 50 53 55 89 91 93 | 1-11 |
| both | 1 5 11 12 13 14 15 28 33 36 46 50 53 55 65 71 75 76 81 89 | 1-12 |

Mean |error| / ensemble std over the 5 statistics and the responses (`0_param_clustering_representativeness.csv`):

| case | responses | weighted reps | equal weights | random 20, median | random 20, P90 |
|---|---|---|---|---|---|
| layout1 | clustered on (L1) | 0.028 | 0.178 | 0.129 | 0.317 |
| layout1 | not clustered on (L2) | 0.087 | 0.149 | 0.138 | 0.356 |
| layout2 | clustered on (L2) | 0.039 | 0.187 | 0.138 | 0.356 |
| layout2 | not clustered on (L1) | 0.073 | 0.090 | 0.129 | 0.317 |
| both | all | 0.059 | 0.134 | 0.133 | 0.337 |

Difference between the layouts (L2 − L1), weighted mean of the representatives against the ensemble mean (error / std of the difference):

| response | ensemble | layout1 | layout2 | both |
|---|---|---|---|---|
| NPV (MM$) | 16.75 | 14.05 (−0.08) | 11.62 (−0.16) | 16.43 (−0.01) |
| max dCFS fault 0 (MPa) | −0.057 | −0.060 (−0.04) | −0.058 (−0.02) | −0.053 (+0.06) |
| max dCFS fault 1 (MPa) | 0.098 | 0.080 (−0.04) | 0.022 (−0.18) | 0.084 (−0.03) |

Findings:
1. **The weights are essential.** Weighted, the representatives reproduce the statistics of the responses they were clustered on 2-5x better than a typical random subset. With equal weights they are no better than random (k-means gives small clusters to the extremes, which equal weights over-represent). The optimization objective over the 20 sets must use `weight`.
2. **Recommendation: case "both".** It is the only case that keeps the difference between the two layouts for all three responses (|error| ≤ 0.06 std), which is what an optimizer compares. Sets chosen on one layout represent the other layout less well (0.073-0.087 instead of 0.028-0.039), so new layouts in the optimization will be represented less well than the clustering suggests; "both" averages over two layouts and is the best available proxy for that.
3. **Tails are reproduced less well than the mean**: in "both" the P90 errors reach −0.26 std (fault 1, layout 2) and the P50 −0.19 std (fault 0, layout 2). If the optimization uses a risk measure of delta CFS (P90, maximum over the ensemble) rather than a weighted mean, check it on the ensemble; the ensemble maximum is not always among the representatives.
4. **The 20 sets are not unique.** The k-means objective has many near-equal minima (inertia 28.8-29.6 over seeds), and other seeds give 11-19 of the same 20 sets with similar errors (in-sample 0.04-0.065 for "both"). A difference of 3e-14 in the input (csv round trip) gave a different solution, so the features are rounded to 1e-10 before clustering; the result from the saved csv now equals the notebook's.
5. Parameter set 79 (cases 79 and 175, rerun without the boundary aquifer) is in cluster 8 of "both" (representative 28), not a representative.
6. Parameter sets selected in all three cases: 50 and 53.

## Open points

- Confirm the case ("both" recommended), the number of sets (20), equal weights of NPV and delta CFS columns (with 6 columns, delta CFS has 4 of 6), and no log of delta CFS (right-skewed, 0.03-2.9 MPa).
- An alternative selection rule, if wanted: among several k-means solutions, keep the one that best reproduces the ensemble statistics instead of the lowest inertia.
- After the optimization: validate the optimized layouts on all 96 sets, and compare the weighted 20-set objectives with the 96-set ones (the real test of the representatives).

## Weighting and clustering method for NSGA-II (2026-10-14)

Question (human): with NSGA-II (maximize NPV, minimize delta CFS), does weighting make sense, and should other clustering algorithms be considered? Script: `02_code/scripts/qc_compare_selection_methods.py`, output `qc_compare_selection_methods_output.txt`. delta CFS objective per set = max over the two faults (fault 1 in all 192 cases). Objectives per layout: mean NPV; mean, P90 and max of delta CFS over the sets. Median |error| / std over 10 k-means / k-medoids seeds (Ward is deterministic) and 1000 random subsets; `_diff` = error of the layout difference L2 - L1, which is what the Pareto ranking depends on.

| | k-means (6 features), weighted | k-means (6), equal | k-means on objectives only (NPV, max dCFS per layout), weighted | k-medoids (6), weighted | Ward (6), weighted | random 20 |
|---|---|---|---|---|---|---|
| mean NPV L1 / L2 | 0.045 / 0.018 | 0.104 / 0.075 | 0.009 / 0.012 | 0.043 / 0.013 | 0.017 / 0.037 | 0.134 / 0.137 |
| mean dCFS L1 / L2 | 0.022 / 0.050 | 0.069 / 0.178 | 0.011 / 0.006 | 0.013 / 0.030 | 0.029 / 0.007 | 0.137 / 0.141 |
| P90 dCFS L1 / L2 | 0.084 / 0.134 | 0.092 / 0.417 | 0.129 / 0.028 | 0.056 / 0.027 | 0.119 / 0.248 | 0.253 / 0.240 |
| max dCFS L1 / L2 | 0.370 / 0.000 | same | 0.370 / 0.000 | 0.635 / 0.000 | 0.635 / 0.000 | 0.635 / 0.587 |
| diff: mean NPV | 0.126 | 0.119 | 0.043 | 0.143 | 0.097 | 0.135 |
| diff: mean dCFS | 0.044 | 0.154 | 0.024 | 0.033 | 0.040 | 0.141 |
| diff: P90 dCFS | 0.217 | 0.716 | 0.147 | 0.138 | 0.169 | 0.312 |
| diff: max dCFS | 0.650 | 0.650 | 0.650 | 1.114 | 1.114 | 0.650 |

Findings:
- Weighting: yes, for any aggregate that is meant to stand for the ensemble (mean, P90, CVaR). Equal weights double to triple the errors of the means and make P90 differences worse than random. The weights are not between NPV and delta CFS: NSGA-II keeps them as separate objectives.
- The worst case (max over the sets) is a poor objective with 20 representatives: the ensemble maximum is in the subset only if the extreme set happens to be a singleton cluster (here layout 2 yes, layout 1 no), and the error of the layout difference (0.65-1.1 std) is no better than random. Use the weighted mean or weighted P90 / CVaR of delta CFS.
- Algorithm: k-means, k-medoids and Ward differ less than the choice of features and weights; k-medoids is somewhat better for P90, Ward is deterministic. Clustering on the objectives themselves (NPV and max-over-faults delta CFS per layout) is clearly better for the means and the NPV difference (0.043 vs 0.126) than the current 6 features, in which fault 0 takes 2 of 6 columns but never sets the objective.
- Limits: only two layouts, and both were used for the clustering (in-sample, optimistic); the real test is the validation of the optimized layouts on all 96 sets.

### Log-transformed delta CFS (follow-up, same day)

The script was extended with log10(delta CFS) variants of both feature sets (output file overwritten with the extended run; the table above is unchanged in it). Score = mean of the median |error| over mean NPV, mean and P90 delta CFS for both layouts and their difference (cluster weights):

| features | k-means | k-medoids | Ward |
|---|---|---|---|
| 6 features (NPV, dCFS fault 0, fault 1 per layout) | 0.082 | 0.055 | 0.085 |
| 6 features, log dCFS | 0.081 | 0.054 | 0.074 |
| objectives (NPV, max-over-faults dCFS per layout) | 0.046 | **0.028** | 0.051 |
| objectives, log dCFS | 0.056 | 0.037 | 0.153 |
| random 20, equal weights | 0.181 | | |

- The log does not help: neutral with 6 features, worse with the objective features, and much worse for the maximum (k-means: 0.37 → 0.94 std for layout 1), because it compresses the high tail, so the extreme sets no longer get their own clusters. The objective is a weighted mean (or P90) of delta CFS in MPa, which is dominated by the large values; clustering should keep them apart. A log makes sense only if the objective itself is defined on log delta CFS.
- Best: k-medoids on the objective features with cluster weights (0.028, against 0.082 for the current k-means on 6 features). With equal weights every method is about as good as random (0.16-0.38).


## Final method: k-medoids on the objectives (human decision, 2026-10-14)

Decision (human, after the comparison above): cluster on the optimization objectives, NPV and max-over-faults delta CFS of each layout (4 columns for "both"), with k-medoids, no log; the NSGA-II objectives over the representatives are aggregated with the cluster weights.

Code: `post_representative_sets.py` (md5 `fb3c5e94a73a3f5e18ae865d9b5238f1`): new column `dCFS_max_MPa_L<l>`; `response_columns(..., responses=)` with groups 'npv', 'dCFS_max', 'dCFS_faults' (`OBJECTIVES` = npv + dCFS_max); `kmedoids` (PAM, 20 starts, the first a greedy BUILD; checked against brute force in a test); `cluster_representatives(method='kmedoids' | 'kmeans')`. Notebook md5 `8b1107580c2f884a2d31a3e4b67f4283`: Step 0 `responses = ('npv', 'dCFS_max')`, `method = 'kmedoids'`; Step 3 reports every response (also per fault). 52 tests pass. The notebook was executed end to end (save folder redirected to scratch, 23 s); the output files in this folder are from that run.

| case | features | representatives (param_id) | in-sample error (weighted) | not clustered on |
|---|---|---|---|---|
| layout1 | NPV, max dCFS of L1 | 3 4 15 19 26 27 34 40 49 54 56 58 59 60 63 70 73 79 87 95 | 0.024 | 0.092 |
| layout2 | NPV, max dCFS of L2 | 1 2 5 18 21 32 36 38 48 49 50 53 70 74 77 80 83 84 86 89 | 0.010 | 0.136 |
| **both** | NPV, max dCFS of L1 and L2 | **1 3 4 12 19 27 28 31 38 39 42 43 47 52 54 55 59 71 83 93** | **0.041** | 0.102 (fault 0 only, not an objective) |

Errors: mean |error| / std over mean, std, P10, P50, P90 (random 20: median 0.12-0.15). "both", layout differences L2 - L1 (error / std of the difference): NPV +0.083, max dCFS +0.057, fault 0 +0.066. The single-layout selections miss the layout difference by up to -0.43 std (NPV, layout2 selection), which again favours "both". Parameter set 79 (no-aquifer rerun) is a member, not a representative, in "both"; it is a representative in "layout1".

Notes from checking the final method:
- k-medoids and k-means are equally good here: across seeds, both give solutions with scores 0.014-0.068 (k-means) and 0.032-0.064 (k-medoids), all reproducing the means to 0.03 std or better; they differ mainly in the P90 of delta CFS. The k-medoids advantage in the comparison table (0.028) came from its single-start solutions and is within this scatter. k-medoids is kept for stability: with 20 starts, several seeds return the same solution, while k-means returned a different solution for each of 12 seeds.
- Choosing, among many clustering solutions, the one that best reproduces the ensemble was tested and rejected: over 41 distinct solutions, the score on layout 1 does not predict the score on layout 2 (Spearman -0.07), so the choice would fit noise rather than improve the representation of new layouts.


## Which aggregate of delta CFS for NSGA-II objective 2 (2026-10-15)

Script `02_code/scripts/qc_compare_risk_measures.py`, output `qc_compare_risk_measures_output.txt`. For the max-over-faults delta CFS: median |error| / std of the estimate from 20 weighted representatives (20 clustering solutions, k-medoids and k-means, 10 seeds each, features NPV + max dCFS of both layouts) and from 500 random subsets (unweighted):

| aggregate | L1 reps / random | L2 reps / random | L2 - L1 reps / random | ensemble L1 / L2 (MPa) |
|---|---|---|---|---|
| mean | 0.017 / 0.136 | 0.008 / 0.136 | 0.028 / 0.146 | 0.881 / 0.979 |
| P80 | 0.028 / 0.252 | 0.152 / 0.212 | 0.270 / 0.343 | 1.670 / 1.587 |
| P90 | 0.024 / 0.256 | 0.107 / 0.238 | 0.213 / 0.315 | 1.972 / 1.819 |
| CVaR70 | 0.004 / 0.211 | 0.039 / 0.195 | 0.062 / 0.301 | 1.858 / 1.779 |
| **CVaR80** | 0.038 / 0.215 | 0.044 / 0.211 | **0.024** / 0.301 | 2.063 / 1.933 |
| CVaR90 | 0.029 / 0.257 | 0.052 / 0.261 | 0.131 / 0.445 | 2.317 / 2.146 |

- The mean and the tail measures rank the two layouts oppositely: layout 2 has the higher mean (+0.098 MPa) but the lower tail (P90 -0.153, CVaR80 -0.130 MPa). The choice of the aggregate therefore changes which layouts the optimization prefers.
- Quantiles (P80, P90) are poorly estimated by 20 weighted points (a step function of 2-4 representatives), especially for the layout difference (0.21-0.27 std). CVaR80 (weighted mean of the worst 20 % of the weight) is estimated about as well as the mean (difference error 0.024) because it averages over 4-5 representatives; CVaR90 averages over only 2-3 (0.131).
- Suggestion (for the human to decide): objective 2 = weighted CVaR80 of the max-over-faults delta CFS (`post_representative_sets.weighted_cvar(values, weights, alpha=0.8)`); the weighted mean if the typical rather than the high-end fault loading is the target. Limits: two layouts, in-sample.
