# GA batch GA_run01_stage3_gen016: check of the processed results (2026-11-24)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage3_gen016_dat_files/` (setup checked in
`03_results/2026-11-23_GA_gen016_check/`). 3000 cases = 30 new layouts (L00607-L00636) x the 100 stage3 sets.

Simulated on Sherlock as four chained arrays of 750 with `--time=1:00:00 --partition=serc,normal`: 53466678, 53466679,
53482105 and 53509923 (array 4 and post1 submitted directly while array 2 was finishing). No case failed, so no reruns.
Post-processing steps:
- post1: 53509926 (3000/3000 on the first pass);
- NPV (post2);
- area integral: Sherlock job 53562732;
- sim_results: post4.

Run: `python check_GA_results.py GA_run01_stage3_gen016 > check_GA_gen016_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage3_gen016`). `check_GA_results.py` is a copy of the
version in `03_results/2026-11-23_GA_gen015_results_check/` (only the usage line changed). `extra_screens_gen016.py` / `.log`
is the gen015 version with the batch name changed and gen016 added to the per-generation loops.

## Result: no problems, ready for the GA

- Simulations: 3000/3000 dat, .out, sr3, one run per case. The last slurm log of every case ends in Normal Termination,
  with no license warning. Every case is usable (mismatch max 0.66%), and the sr3 sizes and md5 list match the check summary.
- Timesteps 66 median, 90 max (case1528). Run time 18 min median, 54 min max (case1539, L00634_P276, 6 min under the
  1:00 limit; its timestep count is not among the highest, so probably a slow node). Next: 44 min (case1542), 43 min (case2837).
- Group-rate swaps (>1%) in 3 cases, all of layout L00628: 2923 (P269, 4 steps), 2902 (P212, 3), 2929 (P252, 1);
  all recovered and usable.
- Throughput: the 3000 cases ended over about 15 h (2026-11-23 14:00 to 11-24 04:00), 62 to 400 per hour.
- Profiles: 3000, 2030-2060, net energy 20.7-120.9 PJ; 101 sample cases (the 100 of the first layout and the last case)
  re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -128.6 .. 319.1 MM$, 2767 of 3000 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.505 < 0.6 (all feasible; 0.505 is the highest so
  far, gen014 0.503), no tensile cells; the sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 3000 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen015; the 30 layouts have layout keys not used before.

## For information: GA progress (120 layouts with all 100 sets)

| layout | mean NPV (MM$) | P10 NPV | min NPV | mean dFST area (km2) | front |
|---|---|---|---|---|---|
| L00630 (gen016) | 194.0 | 116.5 | 53.9 | 0.0126 | 1 |
| L00462 (gen011) | 192.9 | 110.2 | 11.5 | 0.024 | 2 |
| L00625 (gen016) | 190.3 | 111.4 | 5.7 | 0.019 | 2 |
| L00531 (gen013) | 187.6 | 110.3 | 11.6 | 0.021 | 3 |
| L00593 (gen015) | 186.5 | 112.1 | 48.6 | 0.0085 | 1 |
| L00560 (gen014) | 178.8 | 108.8 | 67.1 | 0.0087 | 2 |

L00630 (gen016) is the new best by 100-set mean NPV (194.0, +1.2 over L00462) and by P10 (116.5). It dominates L00462
with about half its mean dFST area (0.0126 vs 0.024 km2), and its worst case is 53.9 vs 11.5 MM$. It is also the best on
the 40-set means (195.2 vs 193.2), the first new best there since gen011. L00625 (gen016) is third, but its minimum is
only 5.7 MM$.

- First front on the 100-set means: 17 of 120 layouts (17 of 90 after gen015). 2 of them are new in gen016 (L00630, L00636).
- New layouts on the 100-set means, best mean / median mean / best P10: gen014 178.8 / 150.2 / 108.8,
  gen015 186.5 / 140.0 / 112.1, gen016 194.0 / 141.8 / 116.5 MM$.
- On the 40-set means (219 layouts), only L00630 of gen016 is on the first front (20 layouts).
- 100-set vs 40-set means over the 120 layouts: NPV Spearman 0.98, dFST 0.996; mean shift +7.5 MM$.
