# GA batch GA_run01_stage0_gen001: check of the processed results (2026-11-04)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage0_gen001_dat_files/` (setup checked in
`03_results/2026-11-04_GA_gen001_check/`). Simulated on Sherlock, post1 check and area-integrated dFST on Sherlock, NPV
(post2, 11:51) and `sim_results` (post4, 12:28) in the notebooks.

Run: `python check_GA_results.py GA_run01_stage0_gen001 > check_GA_gen001_results.log` (Anaconda python).
Read-only on the batch; recomputed profiles, NPV summary and sim_results go to a scratch folder, by default
`%TEMP%\check_GA_results\<batch name>` (or a folder given as the optional second argument); not needed after the check. `check_GA_results.py` is
the generic version of `03_results/2026-11-04_GA_gen000_results_check/check_GA_gen000_results.py` (batch name as argument,
case count from the GA csv, sample = the 5 cases of the first layout + the last case + any case run more than once) and
adds: sim_results byte-identical to a rerun, case_id/realization against the GA csv, no overlap with earlier generations,
summary of the post-job logs.

## Result: no problems, ready for the GA

- Simulations: 200/200 dat, .out, sr3; one run per case, every slurm log ends in Normal Termination; check summary: every
  case usable (mismatch max 0.77%), sr3 sizes and md5 list = summary.
- Energy/water profiles: 200, 2030-2060 on 1 January, cumulative non-decreasing, net energy 10.9-108.9 PJ; cases 1-5 and 200
  re-extracted from the sr3: identical.
- NPV summary: case-list columns unchanged; every case valued over 30 years (NPV -172.1 .. 261.6 MM$, 126 of 200 positive);
  facility 73-96, 90 MM$, no flowline; CAPEX and well length the same within a layout (18.7-20.7 km); whole summary
  recomputed from the profiles with the post2 Step 0 settings is identical (68 columns).
- Area-integral summary: case-list columns unchanged; every case has a value; layers 2-22, noise floor 1e-4,
  2030-01-01 -> 2060-01-01, fault areas 2.861 / 4.425 km2, 0 / 2 inactive fault cells; max_FST 0.472-0.506, all below 0.6,
  no tensile cells; cases 1-5 and 200 recomputed from the sr3 equal the file to its 8 significant digits.
- `sim_results.csv`: 200 x 6, `case_id` first, case_id and realization = the GA csv row by row, no empty cell, values = the
  summaries, 40 layout keys (one per layout_id); byte-identical to a rerun with the current module; no case_id or layout key
  of gen000.
- Post-job logs: job 51100424 (area integral) stopped at `argument --prefix: expected one argument` before doing anything;
  the resubmitted job 51104558 wrote the summary. No effect on the results.
