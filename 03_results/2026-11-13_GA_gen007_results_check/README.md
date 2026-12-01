# GA batch GA_run01_stage1_gen007: check of the processed results (2026-11-13)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage1_gen007_dat_files/` (setup checked in
`03_results/2026-11-12_GA_gen007_check/`): 990 cases = 40 new layouts x 15 parameter sets + 39 stage0 layouts x their 10
new sets. Simulated on Sherlock (array job 52087586; a first submission, 52087254, was cancelled at 11:48 during the
start of cases 1-3), post1 check job 52087587 (2026-11-12 16:00), NPV (post2, 17:18), area integral (Sherlock job 52138329,
20:44; the first attempt, job 52132873, had the prefix `GA_run01_stage0_gen007` and stopped at the missing case list),
sim_results (post4, 20:58).

Run: `python check_GA_results.py GA_run01_stage1_gen007 > check_GA_gen007_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage1_gen007`). `check_GA_results.py` is a copy of
`03_results/2026-11-04_GA_gen001_results_check/check_GA_results.py` with the comparison against earlier generations changed
for stage1: it finds the processed batch of each earlier generation in any stage, and allows earlier layouts if their
layout key, well length and CAPEX are the same as before and none of their realizations was simulated before.

## Result: no problems, ready for the GA

- Simulations: 990/990 dat, .out, sr3; the last slurm log of every case ends in Normal Termination (cases 1-3 also have
  the cancelled first log); every case usable (mismatch max 0.79%); sr3 sizes and md5 list = check summary.
- Timesteps: 65 median, run time 15 min median, 41 min max. Two runs swapped the producer/injector group rates between
  timesteps for a while (the gen002 case62 problem), both P212 / realization 753 like case62, but recovered and ran
  normally to 2060:
  - case902 (L00315_P212): 290 steps, 179 swaps between days 8 and 60 (rates 22.1/23.0 thousand m3/d), 41 min;
  - case827 (L00310_P212): 109 steps, 24 swaps between days 1.6 and 21, 24 min;
  - both with injection/production mismatch 0.05%. Results usable; no change needed.
- Profiles: 990, 2030-2060, net energy 21.5-113.9 PJ; sample cases 1-10 and 990 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -125.0 .. 285.1 MM$, 911 of 990 positive.
- Area integral: settings and fault areas as stage0; max_FST 0.472-0.483 < 0.6 (all feasible), no tensile cells; the
  11 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 990 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen006. The 40 new layouts have layout keys not used before. The 39
  re-evaluated layouts have the same key, well length and CAPEX as in stage0 and no realization simulated before; each
  now has 15 cases over all generations.

For information (mean NPV per layout, MM$):
- Re-evaluated layouts: the 10 new sets give a higher mean than the 5 stage0 sets (median +30.4), with the same order
  (correlation 0.95; rank correlation of the 5-set and 15-set means 0.98).
- Best 15-set mean: L00280 185.3 (re-evaluated; 169.1 over the 5 stage0 sets), then L00155 181.2, L00294 178.7,
  L00270 175.3, L00254 169.2. Best new layout: L00321 164.5; median new layout 118.7, median re-evaluated 134.3.

Left over: `pre_sim_dat_files/GA_run01_stage0_gen007_dat_files/` (only the log of the failed job 52132873); can be deleted.
