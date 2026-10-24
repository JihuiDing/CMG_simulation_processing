# 2026-10-16 Fault stress ratio of the param_clustering runs (for the NSGA-II constraint)

Question (human): NSGA-II will maximize NPV, minimize the weighted mean of the max delta CFS, subject to a fault stress ratio not exceeding 0.6 (no fault slip). Does the constraint change how the representative parameter subset should be selected?

Script: `02_code/scripts/qc_fault_stress_ratio.py` (read-only). For each of the 192 cases: stress tensors of the fault cells rebuilt from the sr3 (`post_delta_cfs.read_fault_stress`, per-cell fault planes, effective stresses), ratio = |tau| / sigma_n' (no cohesion, as in the FSA notebooks); per fault, the maximum over the fault cells (all layers) at the first (2030) and last (2060) grid output, its layer, the 99th percentile, and the largest increase of a cell. Output: `param_clustering_fault_stress_ratio.csv`.

## Results

| | fault 0 | fault 1 |
|---|---|---|
| max ratio 2030, min / median / max | 0.340 / 0.381 / 0.424 | 0.374 / 0.415 / 0.463 |
| max ratio 2060, min / median / max | 0.340 / 0.382 / 0.426 | 0.374 / 0.418 / 0.466 |
| largest increase of a cell, median / max | 0.003 / 0.010 | 0.022 / 0.085 |
| layer of the maximum (2060) | 1 in all cases | 3 (62), 5 (50), 1 (43) |

- No case comes near 0.6: the largest ratio is 0.466, a margin of 0.13. For these two layouts the constraint is inactive.
- The ratio is set mainly by the initial stress state: the 2060 maximum correlates 0.95 with the 2030 one across cases, and the strongest parameter correlations are the stress gradients (Spearman Sh +0.63, Sv −0.63). The layout changes it little (same parameter set, |L2 − L1| median 0.002, max 0.038; correlation between the layouts 0.93). Correlation with NPV / max delta CFS only 0.27 / 0.36.
- Highest parameter sets (either layout): 86 (0.466), 12 (0.465), 82, 81, 11 (0.459), 55 (0.458), ... Representatives of "both" (k-medoids) include 12 and 55, so the maximum over the 20 representatives (0.462 / 0.465 for layouts 1 / 2) is within 0.004 of the ensemble maximum (0.466 / 0.465), by luck of the clustering rather than by design.
- The maximum of fault 0 is always in layer 1 (the top layer of the model), and often that of fault 1 too: worth checking whether the top layer should count for the constraint (as for the delta CFS maxima near the geomechanics boundaries).

## Implications for the representative subset

- Objective 2 = weighted mean of the max delta CFS: the current selection (k-medoids on NPV and max delta CFS, weights = cluster size / 96) is the best-estimated aggregate (median error 0.017 / 0.008 std per layout, 0.028 for the layout difference; `03_results/2026-10-14_representative_sets/`). No change needed.
- Constraint "no slip in any realization" is a maximum over the ensemble, which a cluster subset does not represent by design. Because the ratio is dominated by the initial stresses, the sets most likely to violate it are known before any new simulation: the sets with the highest ratio, here 86, 12, 82, 81, 11, 55. Suggestion: evaluate the constraint on the 20 representatives plus the few highest-ratio sets not already in them (e.g. 86, 82, 81, 11: about +20 % simulations), with those extra sets carrying no weight in the objectives.
- With a margin of 0.13 and increases up to 0.085, the constraint binds only for layouts that load the faults much more than layouts 1 and 2 (wells closer to the faults). The validation layouts suggested before (some close to fault 1) would show whether it can bind, and which sets are critical then.
