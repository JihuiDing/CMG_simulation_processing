# max FST in the area-integral pass (2026-11-03)

Human request: compute the largest fault stress ratio in post3 dFST area integral, so the GA feasibility column
`max_FST` no longer needs a separate post3 delta FST run.

`post_delta_fst.area_integral_case_row` now also writes, per fault, `fault<f>_max_FST`, `_FST_date`, `_FST_ijk`
(largest ratio of any cell at any time used, start included) and `_max_FST_start`, and `max_FST` over the faults: the
same definitions as `fst_case_row` of the dFST csv. The area-integral columns are unchanged.

`check_area_integral_max_fst.py` -> `check_area_integral_max_fst.log` (DGSA_select_params3, cases 10, 21, 104, 183,
337: largest max_FST, largest gain, a maximum at the start, random; sr3 copied locally): max_FST, per-fault max, its
cell and date and the start maximum equal the dFST csv of sherlock_post_delta_FST.py (layers 2-22); the 23
area-integral columns equal the existing csv (to its 8 digits). No problems.

The Sherlock script run on 2 ordered_real_list cases (scratch output): old rows without max_FST are recomputed, a
rerun keeps the new rows, I_dFST unchanged; max_FST 0.472 (fault1), as predicted for SH_azi 160 (0.471,
03_results/2026-11-02_GA_seed_scan/).
