# GA batch GA_run01_stage0_gen002: check of the processed results (2026-11-05)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage0_gen002_dat_files/` (setup checked in
`03_results/2026-11-04_GA_gen002_check/`; case62 with its own well control, see
`03_results/2026-11-04_GA_gen002_case62_wellctrl/`). Simulated on Sherlock (job 51117272; reruns 51135045 for case62 and
case172), post1 check 51135050, NPV (post2, 07:54) and area integral (Sherlock job 51210485, 08:02), sim_results (post4, 08:03).

Run: `python ../2026-11-04_GA_gen001_results_check/check_GA_results.py GA_run01_stage0_gen002 > check_GA_gen002_results.log`
(Anaconda python; read-only on the batch; recomputed files in `%TEMP%\check_GA_results\GA_run01_stage0_gen002`).

## Result: no problems, ready for the GA

- Simulations: 200/200 dat, .out, sr3; the last run of every case ends in Normal Termination (case62 and case172 run
  again); every case usable (mismatch max 0.87%); sr3 sizes and md5 list = check summary.
- Profiles: 200, 2030-2060, net energy 11.4-110.9 PJ; cases 1-5, 62, 172, 200 re-extracted from the sr3: identical.
- NPV: whole summary recomputed from the profiles = the file (68 columns); NPV -169.5 .. 265.6 MM$, 133 of 200 positive.
- Area integral: settings and fault areas as gen000/gen001; max_FST 0.472-0.489 < 0.6 (all feasible), no tensile cells;
  the 8 sample cases recomputed from the sr3 = the file to 8 significant digits.
- sim_results: 200 x 6, case_id first, = the GA csv row by row, values = the summaries, byte-identical to a rerun;
  no case_id or layout of gen000/gen001.
- case62 (L00107_P212): NPV 33.2 MM$ (rank 121 of 200; the same layout in the other realizations 56.6-211.2 MM$),
  max_FST 0.4721.
- Post-job logs: 51117278 is the first post1 check (before the reruns: case172 unusable), superseded by 51135050.

Change to the check (this run): the sample area-integral recomputation reads an md5-verified local copy of the sr3
(`copy_local_first=True`); the first attempt failed reading case2.sr3 over Z: ('bad local heap signature') although the
file's md5 equals the check summary.
