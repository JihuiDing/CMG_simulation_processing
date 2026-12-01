# GA batch GA_run01_stage3_gen014: check of the processed results (2026-11-22)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage3_gen014_dat_files/` (setup checked in
`03_results/2026-11-20_GA_gen014_check/`). 4800 cases = 30 new layouts (L00547-L00576) x the 100 sets P201-P300, plus
30 re-evaluated layouts x the 60 sets new in stage3.

Simulated on Sherlock as five chained arrays of 960 with `--time=1:00:00 --partition=serc,normal`: 53130102, 53130113,
53177871, 53221620 and 53238519. 15 cases of 53130102 aborted at startup on 2026-11-20 15:05-15:23 with CMG licensing
errors 44 (no license server) and 21 (all licenses in use). They were rerun as 53328650 (cases 318, 338, 350, 369, 380,
386, 387, 389, 390, 401, 407, 409, 424, 425, 426). Post-processing steps:
- post1: 53238794 (4785/4800), rerun as 53328653 (4800/4800);
- NPV (post2): the 15 profiles were added after the first pass of Step 2;
- area integral: Sherlock job 53343060;
- sim_results: post4.

Run: `python check_GA_results.py GA_run01_stage3_gen014 > check_GA_gen014_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage3_gen014`). `check_GA_results.py` is a copy of the
version in `03_results/2026-11-20_GA_gen013_results_check/` (only the usage line changed). The extra screens are in
`extra_screens_gen014.py` / `.log`.

## Result: no problems, ready for the GA

- Simulations: 4800/4800 dat, .out, sr3. The last slurm log of every case ends in Normal Termination. Cases 295-298 and
  317 carry only the license grace-period warning, as in gen012. Every case is usable (mismatch max 0.89%), and the
  sr3 sizes and md5 list match the check summary. The ERROR line in `slurm-post_run-53238794.out` is from the post1 run
  before the reruns.
- Timesteps 65 median, 97 max (case4556). Run time 15 min median, 47 min max (case115), within the 1:00 limit.
- Group-rate swaps (>1%) in 6 cases: 3963 (L00574_P231, realization 772, 5 steps, days 1.9-5.5), plus 2946, 3316,
  3946, 3970 and 3988 (1 step each). All recovered and all are usable. The realizations differ from the recurrent ones
  of stage2 (753, 775, 825).
- Throughput: the 4800 cases ended over about 33 h (2026-11-20 14:00 to 11-21 22:00), 4 to 424 per hour; the 15 reruns
  on 11-22 10:00-11:00.
- Profiles: 4800, 2030-2060, net energy 15.6-121.2 PJ; 81 sample cases re-extracted from the sr3: identical. The sample
  is the 60 cases of the first layout, the last case, the 15 reruns and the 5 warning cases.
- NPV: whole summary recomputed from the profiles = the file; NPV -152.9 .. 320.2 MM$, 4504 of 4800 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.503 < 0.6 (all feasible), no tensile cells; the
  sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 4800 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen013. The 30 new layouts have keys not used before. The 30 re-evaluated
  layouts keep their key, well length and CAPEX, have no realization simulated before for them, and now have 100 sets.

## For information: GA progress

40-set means (stage2 sets; 159 layouts). The best is still L00462 (gen011) at 193.2 MM$. gen014's best new layout is
L00556 at 182.1 (8th), and it is on the first front. New layouts, best / median / upper quartile of the 40-set mean:

| generation | best | median | upper quartile | new layouts on front 1 |
|---|---|---|---|---|
| gen011 | 193.2 | 136.8 | 155.1 | 4 |
| gen012 | 181.4 | 141.5 | 161.6 | 0 |
| gen013 | 186.9 | 138.3 | 159.3 | 4 |
| gen014 | 182.1 | 140.7 | 158.3 | 3 (L00556, L00560, L00561) |

100-set means (60 layouts; mean over the 100 sets):

| layout | mean NPV (MM$) | min NPV (MM$) | mean dFST area (km2) | front |
|---|---|---|---|---|
| L00462 (gen011) | 192.9 | 11.5 | 0.024 | 1 |
| L00531 (gen013) | 187.6 | 11.6 | 0.021 | 1 |
| L00380 (gen009) | 180.9 | 20.0 | 0.016 | 1 |
| L00280 (gen006) | 180.8 | 25.1 | 0.011 | 1 |
| L00560 (gen014) | 178.8 | 67.1 | 0.009 | 1 |
| L00556 (gen014) | 178.4 | 24.8 | 0.011 | 2 |

How well the 40 stage2 sets represent the 100, over the 60 layouts:
- Ranking: the 100-set means rank the layouts almost exactly as the 40-set means (NPV Pearson 0.988, Spearman 0.983;
  dFST 0.996).
- NPV level: the 60 new sets give a slightly higher mean NPV (155.4 vs 145.6 MM$ on the same layouts), so the
  100-set means are on average 5.9 MM$ above the 40-set means (-3.8 .. +26.9).
- Worst case: the new sets contain much worse cases. The minimum NPV per layout drops strongly (L00462: 49.8 to
  11.5 MM$; front-1 layouts with low dFST go down to -153 MM$). L00560 keeps the highest minimum (67.1 MM$) among the
  top layouts.

First front on the 100-set means: 22 of the 60 layouts, 2 of them new in gen014 (L00560, L00561).
