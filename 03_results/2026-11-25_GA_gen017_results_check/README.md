# GA batch GA_run01_stage3_gen017: check of the processed results (2026-11-25)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage3_gen017_dat_files/` (setup checked in
`03_results/2026-11-24_GA_gen017_check/`). 3000 cases = 30 new layouts (L00637-L00666) x the 100 stage3 sets.

Simulated on Sherlock as four chained arrays of 750 with `--time=1:00:00 --partition=serc,normal`: 53585988, 53585996,
53614652 and 53631690.

case170 (L00638_P274) hit the 1:00 limit at day 18. The two recycling group targets swapped every timestep, as in gen002
case62. It was rerun as 53672840 with the injector group target removed from case170.dat only
(`03_results/2026-11-25_GA_gen017_case170_wellctrl/`; template unchanged).

Post-processing steps:
- post1: 53631698 (2999/3000), rerun as 53672841 (3000/3000);
- NPV (post2);
- area integral: Sherlock job 53686020;
- sim_results: post4.

Run: `python check_GA_results.py GA_run01_stage3_gen017 > check_GA_gen017_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage3_gen017`). `check_GA_results.py` is a copy of the
version in `03_results/2026-11-24_GA_gen016_results_check/` with one addition. If reading a sample sr3 over Z: fails
while re-extracting its profile, the profile is extracted again from a local copy whose md5 equals the md5 list.

Why the addition: the first run stopped on case100.sr3 with a constant time axis ("bad read?"). The file is intact:
its md5 equals the list, and the profile extracted from a local copy equals the file. In the second run case100 read
fine and case93 failed the same way, and its local copy also matched. These are occasional SMB read failures, as for
the area integral since gen002. The area-integral step already uses local copies. `extract_case_checked` raises on such
a read and does not write a wrong profile.

`extra_screens_gen017.py` / `.log` is the gen016 version with the batch name changed and gen017 added to the
per-generation loops.

## Result: no problems, ready for the GA

- Simulations:
  - 3000/3000 dat, .out, sr3. The last slurm log of every case ends in Normal Termination, with no license warning.
  - Every case is usable; mismatch max 1.01% (case2370), median 0.008%. The sr3 sizes and md5 list match the check
    summary.
  - The post1 log 53631698 lists case170: that is the run before the rerun.
- case170 rerun:
  - Normal Termination after 20 min, 75 timesteps, no rate swap.
  - Production = injection: 2.37e4 m3/d at the start, 1.76e4 in 2060; per-step difference at most 2.4% in the first
    weeks; cumulative mismatch 0.14%.
  - NPV 52.4 MM$.
- Timesteps 65 median, 162 max (case90). Run time 15 min median, 41 min max (case237), within the 1:00 limit.
- Group-rate swaps (>1%) in 8 more cases, all recovered and usable (mismatch 0.03-0.30%):
  - case90 (L00637_P261): 79 swaps over days 1.4-51, 162 steps, 27 min;
  - case164 (L00638_P300): 31 swaps, days 2.6-7.3;
  - case947 (L00646_P235): 9 swaps;
  - cases 88, 916, 2, 23 and 958: 1-2 swaps each.
  All are in layouts L00637, L00638 and L00646 (case170 is L00638 too), with 8 different realizations. The swaps come
  from the layout, not from one realization.
- Throughput: the cases ended over about 15 h (2026-11-24 14:00 to 11-25 05:00), 62 to 403 per hour; case170 rerun on
  11-25 08:32.
- Profiles:
  - 3000 profiles, 2030-2060, net energy 12.9-120.4 PJ.
  - 102 sample cases (the 100 of the first layout, case170 and the last case) re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -162.7 .. 311.7 MM$, 2715 of 3000 positive.
- Area integral:
  - Settings and fault areas as before.
  - max_FST 0.472-0.486 < 0.6 (all feasible), no tensile cells.
  - The sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 3000 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen016; the 30 layouts have layout keys not used before.

## For information: GA progress (150 layouts with all 100 sets)

| layout | mean NPV (MM$) | P10 NPV | min NPV | mean dFST area (km2) | front |
|---|---|---|---|---|---|
| L00630 (gen016) | 194.0 | 116.5 | 53.9 | 0.0126 | 1 |
| L00462 (gen011) | 192.9 | 110.2 | 11.5 | 0.024 | 2 |
| L00625 (gen016) | 190.3 | 111.4 | 5.7 | 0.019 | 2 |
| L00593 (gen015) | 186.5 | 112.1 | 48.6 | 0.0085 | 1 |
| L00648 (gen017) | 184.2 | 110.3 | 63.8 | 0.0110 | 2 |
| L00661 (gen017) | 183.1 | 110.3 | 55.1 | 0.0054 | 1 |

gen017 has no new best: L00630 (gen016) still leads on mean NPV and P10.

- L00661 (gen017) is on the first front. It has 11 MM$ less mean NPV than L00630 for less than half its mean dFST area
  (0.0054 vs 0.0126 km2), and a higher minimum NPV (55.1 vs 53.9 MM$).
- L00648 (gen017) has the second-highest minimum NPV among the top layouts (63.8 MM$, after L00560 with 67.1).
- New layouts on the 100-set means, best mean / median mean / best P10:

  | generation | best mean | median mean | best P10 |
  |---|---|---|---|
  | gen014 | 178.8 | 150.2 | 108.8 |
  | gen015 | 186.5 | 140.0 | 112.1 |
  | gen016 | 194.0 | 141.8 | 116.5 |
  | gen017 | 184.2 | 136.9 | 110.3 |

  The median has not risen since gen014.
- First front on the 100-set means: 15 of 150 layouts (17 of 120 after gen016). 2 of them are new in gen017 (L00661,
  L00656). L00596 and L00606 (gen015) and L00226, L00405 dropped off.
- On the 40-set means (249 layouts): 4 gen017 layouts are on the first front (19 layouts). L00648 is 6th (187.0).
- 100-set vs 40-set means over the 150 layouts: NPV Spearman 0.98, dFST 0.996; mean shift +8.1 MM$.
