# GA batch GA_run01_stage2_gen013: check of the processed results (2026-11-20)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage2_gen013_dat_files/` (setup checked in
`03_results/2026-11-19_GA_gen013_check/`): 1200 cases = 30 new layouts (L00517-L00546) x the 40 parameter sets.
Simulated on Sherlock as two chained arrays, 52970972 (cases 1-1000) and 52970974 (1001-1200); on 2026-11-19 ~16:45 the
pending tasks were changed to `TimeLimit=1:15:00` and `Partition=serc,normal` (low fairshare, full serc partition).
Post1 check job 52970976 (2026-11-20 07:24), NPV (post2, 08:09), area integral (Sherlock job 53095588, 08:33),
sim_results (post4, 08:49).

Run: `python check_GA_results.py GA_run01_stage2_gen013 > check_GA_gen013_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage2_gen013`). `check_GA_results.py` is a copy of the
version in `03_results/2026-11-18_GA_gen012_results_check/` (only the usage line changed).

## Result: no problems, ready for the GA

- Simulations: 1200/1200 dat, .out, sr3; one run per case, every slurm log ends in Normal Termination, no FATAL or
  license message; every case usable (mismatch max 0.70%); sr3 sizes and md5 list = check summary.
- Timesteps 66 median, 98 max (case237); run time 18 min median, 41 min max (within the 1:15 limit). Only case331
  (L00524_P242, realization 783) swapped the group rates, 6 steps on days 8-15, recovered, mismatch 0.27%.
- Throughput: the 1200 cases ended over about 21 h (2026-11-19 10:00 to 11-20 07:30), in bursts (322 in the 11:00 hour,
  1-3 per hour 16:00-18:00).
- Profiles: 1200, 2030-2060, net energy 19.0-120.0 PJ; 41 sample cases re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -135.8 .. 314.7 MM$, 1098 of 1200 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.495 < 0.6 (all feasible), no tensile cells; the
  sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 1200 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen012; the 30 layouts have layout keys not used before.

## For information: GA progress (129 layouts with all 40 sets; mean over the 40 sets)

| layout | mean NPV (MM$) | min NPV (MM$) | mean dFST area (km2) | max max_FST |
|---|---|---|---|---|
| L00462 (gen011) | 193.2 | 49.8 | 0.029 | 0.499 |
| L00447 (gen010) | 191.8 | 43.9 | 0.029 | 0.501 |
| L00477 (gen011) | 189.5 | 41.9 | 0.029 | 0.502 |
| L00531 (gen013, best new) | 186.9 | 48.9 | 0.024 | 0.494 |
| L00380 (gen009) | 184.7 | 69.1 | 0.017 | 0.485 |

New layouts, best / median / upper quartile of the 40-set mean: gen011 193.2 / 136.8 / 155.1, gen012 181.4 / 141.5 /
161.6, gen013 186.9 / 138.3 / 159.3 MM$. The best mean NPV has not moved since gen011, but gen013 adds 5 layouts to the
first front of (mean NPV max, mean dFST min), now 29 layouts (L00531, L00540, L00526, L00535, L00530); gen012 added none.
