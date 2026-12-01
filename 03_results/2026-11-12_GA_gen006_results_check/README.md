# GA batch GA_run01_stage0_gen006: check of the processed results (2026-11-12)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage0_gen006_dat_files/` (setup checked in
`03_results/2026-11-11_GA_gen006_check/`). Simulated on Sherlock (array job 51990160), post1 check job 51990162
(2026-11-11 20:37), NPV (post2, 2026-11-12 08:44), area integral (Sherlock job 52068445, 08:52), sim_results (post4, 08:56).

Run: `python ../2026-11-04_GA_gen001_results_check/check_GA_results.py GA_run01_stage0_gen006 > check_GA_gen006_results.log`
(Anaconda python; read-only on the batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage0_gen006`).

## Result: no problems, ready for the GA

- Simulations: 200/200 dat, .out, sr3; one run per case, every slurm log ends in Normal Termination; every case usable
  (mismatch max 0.75%); sr3 sizes and md5 list = check summary.
- No stalled or oscillating run (the gen002 case62 problem): 66 timesteps median, 85 max (case175, case180); at most 13
  swapped rate steps in a case (case1, 57 steps; normal runs of earlier generations up to 17, case62 635); run time
  18 min median, 33 min max.
- Profiles: 200, 2030-2060, net energy 17.9-111.1 PJ; cases 1-5 and 200 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file (68 columns); NPV -142.0 .. 270.3 MM$, 160 of 200 positive.
- Area integral: settings and fault areas as gen000-gen005; max_FST 0.472-0.490 < 0.6 (all feasible), no tensile cells;
  the 6 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 200 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun;
  no case_id or layout of gen000-gen005.

For information, mean NPV over the 5 parameter sets per layout (MM$):

| gen | best layout | median layout | positive cases |
|---|---|---|---|
| 000 | 121.8 | 45.3 | 164/280 |
| 001 | 126.0 | 63.1 | 126/200 |
| 002 | 142.1 | 63.9 | 133/200 |
| 003 | 163.7 | 77.2 | 143/200 |
| 004 | 150.0 | 81.1 | 143/200 |
| 005 | 148.6 | 75.4 | 141/200 |
| 006 | 169.1 | 97.0 | 160/200 |
