# GA batch GA_run01_stage2_gen012: check of the processed results (2026-11-18)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage2_gen012_dat_files/` (setup checked in
`03_results/2026-11-17_GA_gen012_check/`): 1200 cases = 30 new layouts (L00487-L00516) x the 40 parameter sets.
Simulated on Sherlock as two chained arrays, 52704466 (cases 1-1000) and 52704468 (1001-1200); first post1 check
52704474 (2026-11-17 16:49: 1192 of 1200 usable); 8 cases rerun as 52826609, post1 check 52826612 (2026-11-18 10:28:
1200 of 1200 usable); NPV (post2, 11:29), area integral (Sherlock job 52869073, 15:47), sim_results (post4, 15:51).

Run: `python check_GA_results.py GA_run01_stage2_gen012 > check_GA_gen012_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage2_gen012`). `check_GA_results.py` is a copy of the
version in `03_results/2026-11-17_GA_gen011_results_check/` with one change to the slurm-log check (below).

## Result: no problems, ready for the GA

- Simulations: 1200/1200 dat, .out, sr3; the last slurm log of every case ends in Normal Termination; every case usable
  (mismatch max 0.72%); sr3 sizes and md5 list = check summary.
- License-server outage on 2026-11-17, about 15:50 to at least 16:06:
  - 8 cases that started at 15:55:16-19 (1131, 1133, 1140, 1141, 1148, 1156, 1165, 1166) stopped after 24 s with
    `Error 44: ... no license servers could be contacted`, leaving 7.5 kB sr3 stubs. Rerun in job 52826609: all ended
    normally (11-15 min), sampled and identical on re-extraction.
  - 6 cases that were running (1083, 1085, 1088, 1101, 1108, 1109) printed the grace-period warning `FATAL ERROR (from
    LICENSING) Unable to contact license server for 15 minutes ... the application will be terminated` at
    16:05:35-16:06:02 and then ended normally 0-4 min later (16:05:50-16:09:03). The warning stands after "Normal
    Termination" in the logs only because of output buffering. The simulation is not affected; post1 found them usable,
    and their profiles and area integrals re-extracted from the sr3 equal the files.
  - Check change in this copy: a log that ends in Normal Termination and whose only FATAL block is this warning
    passes; such cases are listed and added to the sample. The gen011 version failed these 6 logs.
- Timesteps 65 median; run time 19 min median, 39 min max. Four cases swapped the injection and production group rates
  early in the run and recovered (as gen007 case827/902 and gen011 case1097/1212), all usable with equal rates at the end:
  case1167 (L00508_P284, realization 825; 94 steps, days 9-16, mismatch 0.26%), case402 (L00494_P212, 753; 36 steps,
  days 7-21, 0.12%), case1197 (L00508_P234, 775; 25 steps, days 2-22, 0.42%), case423 (L00494_P269, 810; 14 steps,
  days 3-15, 0.06%). Realizations 753, 775 and 825 are the ones with such swaps in gen002, gen007, gen011 and gen012.
- Profiles: 1200, 2030-2060, net energy 23.3-116.9 PJ; 55 sample cases re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -119.9 .. 300.2 MM$, 1129 of 1200 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.488 < 0.6 (all feasible), no tensile cells; the
  55 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 1200 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen011; the 30 layouts have layout keys not used before.

## For information: GA progress (99 layouts with all 40 sets; mean over the 40 sets)

| layout | mean NPV (MM$) | min NPV (MM$) | mean dFST area (km2) | max max_FST |
|---|---|---|---|---|
| L00462 (gen011) | 193.2 | 49.8 | 0.029 | 0.499 |
| L00447 (gen010) | 191.8 | 43.9 | 0.029 | 0.501 |
| L00477 (gen011) | 189.5 | 41.9 | 0.029 | 0.502 |
| L00380 (gen009) | 184.7 | 69.1 | 0.017 | 0.485 |
| L00370 (gen008) | 184.0 | 34.5 | 0.031 | 0.507 |
| L00509 (gen012, best new) | 181.4 | 57.8 | 0.012 | 0.477 |

New layouts, best / median 40-set mean: gen011 193.2 / 136.8, gen012 181.4 / 141.5 MM$. No gen012 layout improves the
best mean NPV or is on the first front of (mean NPV max, mean dFST min) of the 99 layouts (26 layouts, from gen003-gen011);
the population is improving on average, the best end has not moved since gen011.
