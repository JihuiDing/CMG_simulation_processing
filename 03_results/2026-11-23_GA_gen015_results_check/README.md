# GA batch GA_run01_stage3_gen015: check of the processed results (2026-11-23)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage3_gen015_dat_files/` (setup checked in
`03_results/2026-11-22_GA_gen015_check/`). 3000 cases = 30 new layouts (L00577-L00606) x the 100 stage3 sets.

Simulated on Sherlock as four chained arrays of 750 with `--time=1:00:00 --partition=serc,normal`: 53356600, 53356604,
53375851 and 53390914. Array 4 and its post1 job were submitted by a small submitter job that waited for array 2.
Cases 222, 420 and 505 of 53356600 aborted at startup on 2026-11-22 18:25-18:57 with CMG licensing error 24 (could not
contact the license host) and were rerun as 53430502. Post-processing steps:
- post1: 53390916 (2997/3000), rerun as 53430504 (3000/3000);
- NPV (post2);
- area integral: Sherlock job 53450538;
- sim_results: post4.

Run: `python check_GA_results.py GA_run01_stage3_gen015 > check_GA_gen015_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage3_gen015`). `check_GA_results.py` is a copy of the
version in `03_results/2026-11-22_GA_gen014_results_check/` (only the usage line changed). `extra_screens_gen015.py` / `.log`
is the gen014 version with the batch name changed and a 100-set comparison (P10 and minimum NPV) added at the end.

## Result: no problems, ready for the GA

- Simulations: 3000/3000 dat, .out, sr3. The last slurm log of every case ends in Normal Termination, with no license
  warning. Every case is usable (mismatch max 0.85%), and the sr3 sizes and md5 list match the check summary. The ERROR
  line in `slurm-post_run-53390916.out` is from the post1 run before the reruns.
- Timesteps 65 median, 99 max (case365). Run time 16 min median, 48 min max (case2703), within the 1:00 limit.
  No group-rate swaps.
- Throughput: the 3000 cases ended over about 14 h (2026-11-22 16:00 to 11-23 07:00), 37 to 398 per hour; the 3 reruns
  on 11-23 08:00.
- Profiles: 3000, 2030-2060, net energy 19.8-121.7 PJ; 104 sample cases re-extracted from the sr3: identical. The sample
  is the 100 cases of the first layout, the last case and the 3 reruns.
- NPV: whole summary recomputed from the profiles = the file; NPV -135.1 .. 317.8 MM$, 2765 of 3000 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.496 < 0.6 (all feasible), no tensile cells; the
  sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 3000 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen014; the 30 layouts have layout keys not used before.

## For information: GA progress (90 layouts with all 100 sets)

| layout | mean NPV (MM$) | P10 NPV | min NPV | mean dFST area (km2) | front |
|---|---|---|---|---|---|
| L00462 (gen011) | 192.9 | 110.2 | 11.5 | 0.024 | 1 |
| L00531 (gen013) | 187.6 | 110.3 | 11.6 | 0.021 | 1 |
| L00593 (gen015) | 186.5 | 112.1 | 48.6 | 0.0085 | 1 |
| L00380 (gen009) | 180.9 | 105.6 | 20.0 | 0.016 | 2 |
| L00280 (gen006) | 180.8 | 105.2 | 25.1 | 0.011 | 2 |
| L00560 (gen014) | 178.8 | 108.8 | 67.1 | 0.0087 | 2 |

L00593 (gen015) is third by 100-set mean NPV and has the best P10 of all 90 layouts. Compared with L00462, it gives up
6.3 MM$ of mean NPV for about a third of the mean dFST area (0.0085 vs 0.024 km2), and its worst case is 48.6 vs
11.5 MM$. It dominates L00380, L00280 and L00560, which move to front 2.

- First front on the 100-set means: 17 of 90 layouts (22 of 60 after gen014). 4 of them are new in gen015 (L00593,
  L00596, L00577, L00606).
- New layouts on the 100-set means, best / median of the mean NPV: gen014 178.8 / 150.2, gen015 186.5 / 140.0 MM$.
- On the 40-set means (189 layouts), the best is still L00462 (193.2); L00593 is 4th (186.9), and 4 gen015 layouts are
  on the first front.
- 100-set vs 40-set means over the 90 layouts: NPV Spearman 0.98, dFST 0.996; mean shift +6.8 MM$.
