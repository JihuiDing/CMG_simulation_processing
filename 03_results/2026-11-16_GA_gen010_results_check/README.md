# GA batch GA_run01_stage1_gen010: check of the processed results (2026-11-16)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage1_gen010_dat_files/` (setup checked in
`03_results/2026-11-16_GA_gen010_check/`): 600 cases = 40 new layouts (L00417-L00456) x the 15 parameter sets.
Simulated on Sherlock (array job 52528533), post1 check job 52528536 (2026-11-16 10:56), NPV (post2, 11:32),
area integral (Sherlock job 52543767, 11:36), sim_results (post4, 11:58).

Run: `python check_GA_results.py GA_run01_stage1_gen010 > check_GA_gen010_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage1_gen010`). `check_GA_results.py` is a copy of the
stage1 version in `03_results/2026-11-16_GA_gen009_results_check/` (only the usage line changed).

## Result: no problems, ready for the GA

- Simulations: 600/600 dat, .out, sr3; one run per case, every slurm log ends in Normal Termination; every case usable
  (mismatch max 0.67%); sr3 sizes and md5 list = check summary.
- No stalled or oscillating run: 66 timesteps median, 91 max (case383); run time 17 min median, 34 min max. Most
  swapped rate steps: case329 (L00431_P228) with 20, but these are only the printed group rates flickering between
  2.94e4 and 2.95e4 over the whole run (0.3%), not two different rates exchanging as in gen002 case62; next case526
  with 15.
- Profiles: 600, 2030-2060, net energy 27.7-115.6 PJ; sample cases 1-15 and 600 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -98.6 .. 294.3 MM$, 560 of 600 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.498 < 0.6 (all feasible), no tensile cells; the
  16 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 600 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen009; the 40 layouts have layout keys not used before.

For information (layouts with all 15 sets, now 199; mean over the 15 sets):

| layout | mean NPV (MM$) | min NPV (MM$) | mean dFST area (km2) | max max_FST |
|---|---|---|---|---|
| L00447 (gen010) | 193.1 | 71.5 | 0.031 | 0.498 |
| L00380 (gen009) | 185.4 | 97.3 | 0.018 | 0.483 |
| L00370 (gen008) | 185.3 | 68.2 | 0.033 | 0.502 |
| L00280 | 185.3 | 102.8 | 0.012 | 0.477 |
| L00364 (gen008) | 182.8 | 100.7 | 0.012 | 0.476 |

Best / median new layout: gen007 164.5 / 118.7, gen008 185.3 / 132.0, gen009 185.4 / 133.5, gen010 193.1 / 129.8 MM$.
