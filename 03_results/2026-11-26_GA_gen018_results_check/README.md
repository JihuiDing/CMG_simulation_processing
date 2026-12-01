# GA batch GA_run01_stage3_gen018: check of the processed results (2026-11-26)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage3_gen018_dat_files/` (setup checked in
`03_results/2026-11-25_GA_gen018_check/`). 3000 cases = 30 new layouts (L00667-L00696) x the 100 stage3 sets.

Simulated on Sherlock as four arrays of 750 with `--time=1:00:00 --partition=serc,normal`: 53701587, 53701588,
53738631 and 53738636. Arrays 3-4 and post1 were submitted after arrays 1-2 had finished. No case failed, so no reruns.

Post-processing steps:
- post1: 53738638 (3000/3000 on the first pass);
- NPV (post2);
- area integral: Sherlock job 53792571;
- sim_results: post4.

Run: `python check_GA_results.py GA_run01_stage3_gen018 > check_GA_gen018_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage3_gen018`). `check_GA_results.py` is a copy of the
version in `03_results/2026-11-25_GA_gen017_results_check/` (only the usage line changed). That version has the
md5-verified local-copy fallback for failed SMB reads; it was not needed this time.

`extra_screens_gen018.py` / `.log` is the gen017 version with the batch name changed and gen018 added to the
per-generation loops.

## Result: no problems, ready for the GA

- Simulations:
  - 3000/3000 dat, .out, sr3, one run per case.
  - The last slurm log of every case ends in Normal Termination, with no license warning.
  - Every case is usable; mismatch max 0.88% (case564), median 0.009%.
  - The sr3 sizes and md5 list match the check summary.
- Timesteps 65 median, 194 max (case2605). Run time 16 min median, 44 min max (case1547), within the 1:00 limit.
- Group-rate swaps (>1%) in 12 cases, all recovered and usable (mismatch 0.14-0.47%). 7 of them are in layout L00685
  (mean NPV 128.6 MM$):
  - case2605 (L00685_P290): 128 swaps over days 3.8-40, 194 steps, 30 min, NPV 30.4 MM$;
  - case2695 (L00685_P248): 40 swaps, NPV 45.0 MM$;
  - case2629: 8 swaps;
  - cases 1946, 2602, 2652, 2764, 2964, 214, 2623, 2746 and 2990: 1-3 swaps each.
  None stalled as gen017 case170 did.
- Throughput: the 3000 cases ended over about 13 h (2026-11-25 14:00 to 11-26 02:00), 30 to 442 per hour.
- Profiles:
  - 3000 profiles, 2030-2060, net energy 16.3-121.3 PJ.
  - 101 sample cases (the 100 of the first layout and the last case) re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -148.2 .. 319.0 MM$, 2737 of 3000 positive.
- Area integral:
  - Settings and fault areas as before.
  - max_FST 0.472-0.496 < 0.6 (all feasible), no tensile cells.
  - The sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 3000 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen017; the 30 layouts have layout keys not used before.

## For information: GA progress (180 layouts with all 100 sets)

| layout | mean NPV (MM$) | P10 NPV | min NPV | mean dFST area (km2) | front |
|---|---|---|---|---|---|
| L00630 (gen016) | 194.0 | 116.5 | 53.9 | 0.0126 | 1 |
| L00462 (gen011) | 192.9 | 110.2 | 11.5 | 0.024 | 2 |
| L00694 (gen018) | 192.4 | 114.7 | 49.5 | 0.0082 | 1 |
| L00625 (gen016) | 190.3 | 111.4 | 5.7 | 0.019 | 2 |
| L00593 (gen015) | 186.5 | 112.1 | 48.6 | 0.0085 | 2 |
| L00661 (gen017) | 183.1 | 110.3 | 55.1 | 0.0054 | 1 |

L00694 (gen018) is third by mean NPV and second by P10, and it is on the first front.
- Against L00630: 1.6 MM$ less mean NPV for about two thirds of the mean dFST area (0.0082 vs 0.0126 km2).
- It dominates L00593 (gen015: higher mean NPV, lower dFST), which moves to front 2.
- Against L00462: almost the same mean NPV with a third of the dFST area and a much better worst case (49.5 vs
  11.5 MM$).

Other points:
- New layouts on the 100-set means:

  | generation | best mean | median mean | best P10 |
  |---|---|---|---|
  | gen014 | 178.8 | 150.2 | 108.8 |
  | gen015 | 186.5 | 140.0 | 112.1 |
  | gen016 | 194.0 | 141.8 | 116.5 |
  | gen017 | 184.2 | 136.9 | 110.3 |
  | gen018 | 192.4 | 144.6 | 114.7 |

  The gen018 median is the highest since gen014.
- First front on the 100-set means: 16 of 180 layouts (15 of 150 after gen017). 2 of them are new in gen018: L00694, and
  L00678 (99.7 MM$, dFST 0.0012, a low-dFST end member). L00593 dropped off.
- On the 40-set means (279 layouts): L00694 is 3rd (192.8) and the only gen018 layout on the first front (18 layouts).
- 100-set vs 40-set means over the 180 layouts: NPV Spearman 0.985, dFST 0.996; mean shift +8.4 MM$.
