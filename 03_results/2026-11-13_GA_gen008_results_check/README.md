# GA batch GA_run01_stage1_gen008: check of the processed results (2026-11-13)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage1_gen008_dat_files/` (setup checked in
`03_results/2026-11-13_GA_gen008_check/`): 600 cases = 40 new layouts (L00337-L00376) x the 15 parameter sets of gen007.
Simulated on Sherlock (array job 52195884), post1 check job 52195885 (10:13), NPV (post2, 12:12), area integral (Sherlock
job 52224026, 12:23), sim_results (post4, 12:29).

Run: `python check_GA_results.py GA_run01_stage1_gen008 > check_GA_gen008_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage1_gen008`). `check_GA_results.py` is a copy of the
stage1 version in `03_results/2026-11-13_GA_gen007_results_check/`; it finds the processed batch of each earlier generation
in any stage (gen007: `GA_run01_stage1_gen007`, the stray `GA_run01_stage0_gen007_dat_files` has no results).

## Result: no problems, ready for the GA

- Simulations: 600/600 dat, .out, sr3; one run per case, every slurm log ends in Normal Termination; every case usable
  (mismatch max 0.77%); sr3 sizes and md5 list = check summary.
- No stalled or oscillating run: 65 timesteps median, 86 max (case68); at most 13 swapped rate steps in a case
  (case315, early in the run); run time 18 min median, 36 min max.
- Profiles: 600, 2030-2060, net energy 22.6-113.1 PJ; sample cases 1-15 and 600 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -123.1 .. 282.0 MM$, 559 of 600 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.502 < 0.6 (all feasible), no tensile cells; the
  16 sample cases recomputed from the sr3 = the file to 8 significant digits. Highest max_FST 0.502: case62
  (L00370_P212, realization 753), the next 0.495.
- sim_results: 600 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen007; the 40 layouts have layout keys not used before.

For information (layouts with all 15 sets, now 119; mean over the 15 sets):

| layout | mean NPV (MM$) | min NPV (MM$) | mean dFST area (km2) | max max_FST |
|---|---|---|---|---|
| L00370 (gen008) | 185.3 | 68.2 | 0.033 | 0.502 |
| L00280 | 185.3 | 102.8 | 0.012 | 0.477 |
| L00364 (gen008) | 182.8 | 100.7 | 0.012 | 0.476 |
| L00155 | 181.2 | 105.7 | 0.011 | 0.473 |

Median gen008 layout 132.0 MM$ (gen007 new layouts 118.7).
