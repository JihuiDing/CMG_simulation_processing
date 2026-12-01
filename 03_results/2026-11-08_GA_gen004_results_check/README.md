# GA batch GA_run01_stage0_gen004: check of the processed results (2026-11-08)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage0_gen004_dat_files/` (setup checked in
`03_results/2026-11-06_GA_gen004_check/`). Simulated on Sherlock (array job 51383669), post1 check job 51383670
(2026-11-06 17:03), NPV (post2, 2026-11-08 15:03), area integral (Sherlock job 51590224, 15:15), sim_results (post4, 16:36).

Run: `python ../2026-11-04_GA_gen001_results_check/check_GA_results.py GA_run01_stage0_gen004 > check_GA_gen004_results.log`
(Anaconda python; read-only on the batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage0_gen004`).

## Result: no problems, ready for the GA

- Simulations: 200/200 dat, .out, sr3; one run per case, every slurm log ends in Normal Termination; every case usable
  (mismatch max 0.97%); sr3 sizes and md5 list = check summary.
- No stalled or oscillating run (the gen002 case62 problem): 65 timesteps median, 81 max (case22); at most 14 swapped
  rate steps in a case (case63, 63 steps; gen000-gen002 had up to 17 in normal runs, case62 had 635); run time 15 min
  median, 36 min max.
- Profiles: 200, 2030-2060, net energy 11.1-110.1 PJ; cases 1-5 and 200 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file (68 columns); NPV -170.3 .. 266.4 MM$, 143 of 200 positive.
- Area integral: settings and fault areas as gen000-gen003; max_FST 0.472-0.487 < 0.6 (all feasible), no tensile cells;
  the 6 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 200 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun;
  no case_id or layout of gen000-gen003.

For information, mean NPV over the 5 parameter sets per layout (MM$):

| gen | best layout | median layout | positive cases |
|---|---|---|---|
| 000 | 121.8 | 45.3 | 164/280 |
| 001 | 126.0 | 63.1 | 126/200 |
| 002 | 142.1 | 63.9 | 133/200 |
| 003 | 163.7 | 77.2 | 143/200 |
| 004 | 150.0 | 81.1 | 143/200 |
