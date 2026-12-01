# GA batch GA_run01_stage1_gen009: check of the processed results (2026-11-16)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage1_gen009_dat_files/` (setup checked in
`03_results/2026-11-13_GA_gen009_check/`): 600 cases = 40 new layouts (L00377-L00416) x the 15 parameter sets.
Simulated on Sherlock (array job 52274960), post1 check job 52274961 (2026-11-13 22:51), NPV (post2, 2026-11-16 07:50),
area integral (Sherlock job 52525660, 08:06), sim_results (post4, 08:14).

Run: `python check_GA_results.py GA_run01_stage1_gen009 > check_GA_gen009_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage1_gen009`). `check_GA_results.py` is a copy of the
stage1 version in `03_results/2026-11-13_GA_gen008_results_check/`.

## Result: no problems, ready for the GA

- Simulations: 600/600 dat, .out, sr3; one run per case, every slurm log ends in Normal Termination; every case usable
  (mismatch max 0.60%); sr3 sizes and md5 list = check summary.
- No stalled or oscillating run: 66 timesteps median, 87 max (case413); at most 13 swapped rate steps in a case
  (case196, case421, early in the run); run time 18 min median, 41 min max.
- Profiles: 600, 2030-2060, net energy 31.5-112.0 PJ; sample cases 1-15 and 600 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -84.6 .. 279.0 MM$, 558 of 600 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.491 < 0.6 (all feasible), no tensile cells; the
  16 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 600 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen008; the 40 layouts have layout keys not used before.

For information (layouts with all 15 sets, now 159; mean over the 15 sets):

| layout | mean NPV (MM$) | min NPV (MM$) | mean dFST area (km2) | max max_FST |
|---|---|---|---|---|
| L00380 (gen009) | 185.4 | 97.3 | 0.018 | 0.483 |
| L00370 (gen008) | 185.3 | 68.2 | 0.033 | 0.502 |
| L00280 | 185.3 | 102.8 | 0.012 | 0.477 |
| L00364 (gen008) | 182.8 | 100.7 | 0.012 | 0.476 |
| L00155 | 181.2 | 105.7 | 0.011 | 0.473 |

Best / median new layout: gen007 164.5 / 118.7, gen008 185.3 / 132.0, gen009 185.4 / 133.5 MM$.
