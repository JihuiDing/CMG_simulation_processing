# GA batch GA_run01_stage2_gen011: check of the processed results (2026-11-17)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage2_gen011_dat_files/` (setup checked in
`03_results/2026-11-16_GA_gen011_check/`): 2175 cases = 30 new layouts (L00457-L00486) x 40 parameter sets + 39 earlier
layouts x the 25 new stage2 sets. Simulated on Sherlock as three chained arrays (`max_array_tasks=1000`): 52563538
(cases 1-1000), 52583768 (1001-2000), 52583773 (2001-2175); post1 check job 52583776 (2026-11-16 21:29), NPV (post2,
2026-11-17 09:08), area integral (Sherlock job 52682244, 09:39), sim_results (post4, 10:00).

Run: `python check_GA_results.py GA_run01_stage2_gen011 > check_GA_gen011_results.log` (Anaconda python; read-only on the
batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage2_gen011`). `check_GA_results.py` is a copy of the
stage1 version in `03_results/2026-11-16_GA_gen010_results_check/` (only the usage line changed).

## Result: no problems, ready for the GA

- Simulations: 2175/2175 dat, .out, sr3; one run per case (logs of the three array jobs: 1000 + 1000 + 175), every slurm
  log ends in Normal Termination; every case usable (mismatch max 0.90%); sr3 sizes and md5 list = check summary.
- Timesteps: 66 median; run time 16 min median, 57 min max. Two cases swapped the injection and production group rates
  for a while early in the run, as gen007 case827/case902, and recovered:
  - case1097 (L00479_P212, realization 753, as gen002 case62 and gen007 case827/902): 131 swapped steps, days 5.7-83;
    211 timesteps, 57 min; rates equal at the end (2.11e4), mismatch 0.13%; NPV 50.1 MM$.
  - case1212 (L00480_P234, realization 775): 127 swapped steps, days 2.5-34; 210 timesteps, 30 min; rates equal at the
    end (1.65e4), mismatch 0.36%; NPV 44.6 MM$.
  Both are usable. Apart from them, at most 2 swapped steps of more than 1% in a case.
- Profiles: 2175, 2030-2060, net energy 14.3-121.2 PJ; sample cases 1-25 and 2175 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file; NPV -157.6 .. 319.3 MM$, 2020 of 2175 positive.
- Area integral: settings and fault areas as before; max_FST 0.472-0.507 < 0.6 (all feasible), no tensile cells; the
  26 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 2175 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun.
- Earlier generations: no case_id of gen000-gen010; the 30 new layouts have layout keys not used before; the 39
  re-evaluated layouts keep their key, well length and CAPEX, get no realization simulated before, and now have 40 cases
  each.

For information (69 layouts with all 40 sets; mean over the 40 sets, and over the 15 stage1 / 25 new sets):

| layout | mean NPV 40 (MM$) | 15 / 25 sets | min NPV (MM$) | mean dFST area (km2) | max max_FST |
|---|---|---|---|---|---|
| L00462 (gen011) | 193.2 | 194.5 / 192.4 | 49.8 | 0.029 | 0.499 |
| L00447 (gen010) | 191.8 | 193.1 / 191.0 | 43.9 | 0.029 | 0.501 |
| L00477 (gen011) | 189.5 | 190.6 / 188.7 | 41.9 | 0.029 | 0.502 |
| L00380 (gen009) | 184.7 | 185.4 / 184.4 | 69.1 | 0.017 | 0.485 |
| L00370 (gen008) | 184.0 | 185.3 / 183.2 | 34.5 | 0.031 | 0.507 |

For the 39 re-evaluated layouts the 15-set mean predicts the 25-set mean closely (correlation 0.998), so the stage1
ranking holds with 40 sets. New gen011 layouts: best / median 40-set mean 193.2 / 136.8 MM$.
