# GA batch GA_run01_stage0_gen003: check of the processed results (2026-11-06)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage0_gen003_dat_files/` (setup checked in
`03_results/2026-11-05_GA_gen003_check/`). Simulated on Sherlock, post1 check job 51260525 (2026-11-05 17:35), NPV (post2,
09:25), area integral (Sherlock job 51347768, 09:33), sim_results (post4, 09:35).

Run: `python ../2026-11-04_GA_gen001_results_check/check_GA_results.py GA_run01_stage0_gen003 > check_GA_gen003_results.log`
(Anaconda python; read-only on the batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage0_gen003`).

## Result: no problems, ready for the GA

- Simulations: 200/200 dat, .out, sr3; one run per case, every slurm log ends in Normal Termination; every case usable
  (mismatch max 0.81%); sr3 sizes and md5 list = check summary.
- No stalled or oscillating run (the gen002 case62 problem): 65 timesteps median, 76 max; at most 2 swapped rate steps
  in a case; run time 17 min median, 34 min max.
- Profiles: 200, 2030-2060, net energy 11.1-113.2 PJ; cases 1-5 and 200 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file (68 columns); NPV -175.4 .. 273.5 MM$, 143 of 200 positive.
- Area integral: settings and fault areas as gen000-gen002; max_FST 0.472-0.496 < 0.6 (all feasible), no tensile cells;
  the 6 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 200 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun;
  no case_id or layout of gen000-gen002.
