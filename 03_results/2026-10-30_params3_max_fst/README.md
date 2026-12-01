# Absolute maximum fault stress ratio of DGSA_select_params3 (2026-10-30)

Request (human): a regular DGSA (per layout, no layout parameter) on the maximum FST of each fault, to learn which
parameters put the fault closest to failure; I_ΔFST stays the fault-loading objective. The stored
`fault<f>_max_FST_loaded` of the area-integral csv is the maximum over loaded cells only, so the dFST summary was
computed (DECISIONS/change log 2026-10-30: `fst_case_row` extended with `max_FST_start` and the area-weighted
`p99_FST`).

## Run
Human, Sherlock job 50312756 (finished 2026-10-30 09:44): `sherlock_post_delta_FST.py --prefix DGSA_select_params3
--k-range 2,22` -> `DGSA_select_params3_dat_files/0_DGSA_select_params3_dFST_summary.csv`, 800 of 800 cases, no
skipped case, no error. Per fault: `max_FST` (all active cells, layers 2-22, 2030 and 2060), its date and cell,
`max_FST_start` (2030 only), `p99_FST` (area-weighted 99th percentile, largest over the two dates), plus the max dFST
columns.

## Check: `check_dfst_summary.py` (log `check_dfst_summary.log`) - no problems
- 800 rows in case-list order, no note, no missing value; settings layers 2-22, 2030-01-01 -> 2060-01-01; cell counts
  equal the area-integral csv (5838 / 9154 active cells; fault1 has 2 inactive cells in layers 2-22); no tensile cell.
- Internal relations hold for every case and fault: max_FST >= max_FST_start, >= p99_FST, >= FST_at_max;
  FST_at_max - FST_start_at_max = max_dFST; totals = max over the faults; max_FST = max_FST_start where the maximum is
  at 2030.
- Against the area-integral csv: max_FST >= max_FST_loaded everywhere, and equal (2e-6) wherever the maximum grew above
  the 2030 maximum (545 / 610 cases of fault0 / fault1).
- 12 cases recomputed independently over Z: with `post_delta_fst.fst_case_row` (the 4 extremes 21, 705, 642 and the
  p99 maximum, plus 8 random): every numeric column within 5e-7 (the csv has 6 decimals), dates and cells identical.

## What the values show
| | fault0 | fault1 |
|---|---|---|
| max_FST: min / median / max | 0.327 / 0.378 / 0.436 | 0.367 / 0.423 / 0.574 |
| max_FST_start (2030) median / max | 0.377 / 0.434 | 0.416 / 0.466 |
| maximum reached at 2030 / 2060 | 231 / 569 cases | 172 / 628 cases |
| max_FST - max_FST_start: median / max | 0.0004 / 0.020 | 0.0011 / 0.171 |
| max_FST - p99_FST: median / max | 0.012 / 0.021 | 0.0015 / 0.091 |
| cell of the maximum | 5 distinct: 23-82-2 (497), 24-79-12 (274), 23-79-14 (25) | 55 distinct: 46-204-17 (125), 45-209-3 (119), 88-82-5 (84), 48-200-4 (72) |

- fault0: the maximum is the initial stress state (the operations add 0.0004 in the median, at most 0.02) and sits in one
  of 3 cells. A DGSA on it is a sensitivity of the stress field relative to the fault orientation.
- fault1: mostly static too (median gain 0.001), but the high-loading S01/S02 cases add up to 0.17 (case 21: 0.402 -> 0.574
  at cell 86-83-18); p99 follows the max within 0.002 in the median, so the maximum is not one odd cell; the 0.09 gap
  of case 21 is the local loading near the wells.
- The constraint FST <= 0.6 is met by every case (largest 0.574).

## Next
post4 with `responses = ('npv', 'dFST_area_sum', 'FST_faults', 'FST_p99_faults')` -> columns `FST_fault<f>_L<S>`,
`FST_p99_fault<f>_L<S>`; regular per-layout DGSA on them.

## Regular DGSA on the maximum FST (2026-10-30, human request)
- `assemble_params3_fst.py` (+ `.log`): post4 Steps 1-2 with the FST responses added; rewrote
  `0_DGSA_select_params3_DGSA_params_responses.csv` (200 x 57; the 29 earlier columns unchanged, asserted). New columns
  `FST_fault<f>_L<S>`, `FST_p99_fault<f>_L<S>`.
- `run_regular_dgsa_fst.py` (+ `.log`, `regular_dgsa_fst_sensitivity.csv`, `pareto_FST_fault0.png`, `pareto_FST_fault1.png`):
  one layout and one response at a time (no layout parameter), 200 sets each, human's package settings (k-medoids k = 3,
  n_rep 5, seed 100, quantile L1, alpha 0.95 with 0.91/0.99 as CI, mean over clusters, 3000 draws).

Standardized sensitivity (> 1 sensitive), max FST | P99:

| | fault0 S01 / S02 / S03 / S04 | fault0 P99 | fault1 S01 / S02 / S03 / S04 | fault1 P99 |
|---|---|---|---|---|
| Sh | 2.29 / 2.29 / 2.32 / 2.71 | 2.0-2.2 | 2.66 / 2.63 / 2.71 / 2.70 | 2.5-2.7 |
| Sv | 2.49 / 2.49 / 2.44 / 2.26 | 2.0-2.1 | 1.91 / 2.24 / 2.81 / 2.73 | 2.8 |
| SH_azi | 2.42 / 2.42 / 2.37 / 1.93 | 2.8-2.9 | 0.4-0.8 | 0.6-0.8 |
| THEXPCOEF | < 0.5 | < 0.6 | **1.06 / 1.03** / 0.39 / 0.27 | < 0.45 |
| next | AZ 0.8-0.9, THCOND 0.8-0.9 | AZ 0.8-1.06 | PV, FTM1 0.6-0.9 | PV 0.8-0.9, FTM1 0.7-0.9 |

- Both faults: the proximity to failure is set by the stress state - Sh and Sv on both, SH_azi on fault0 only
  (fault0's cells that hold the maximum strike so that the SH direction matters; on fault1 SH and its azimuth are
  below 0.85 everywhere). SH's gradient itself is never sensitive (0.4-0.8). Initial pressure is not sensitive (<= 0.9).
- The results are the same in all four layouts (fault0 S01 and S02 identical to 2 decimals: same clustering) and the same
  for P99 as for the max, so the maximum is not a single-cell artefact and the layout can be ignored for this question.
  The one layout-dependent item is THEXPCOEF on fault1 for S01/S02 (1.06 / 1.03, CI 0.9-1.2): the cold front of the
  layouts near fault1 adds up to 0.17 to the maximum (case 21), and that part scales with the thermal expansion
  coefficient; it is absent in P99 and in S03/S04.
- Not sensitive on either fault: the porosity/permeability parameters (P_mean <= 0.74), Temp_grad, PR, E, HCAP, KVKH,
  FTM - everything that drives NPV and I_dFST. So the parameters that load the fault (THEXPCOEF, PR, P_mean, layout) and
  those that put it near failure (Sh, Sv, SH_azi) are different sets; only THEXPCOEF appears in both, for the layouts
  near fault1.
- Reading: with FST <= 0.574 in every case the constraint is never active in params3; the DGSA says which stress-field
  uncertainties would have to be narrowed to tighten the margin: the Sh and Sv gradients first, then SH's azimuth for
  fault0.
