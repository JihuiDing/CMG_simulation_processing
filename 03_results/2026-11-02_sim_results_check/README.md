# Check of the params3 simulation-results table (2026-11-02)

Request (human): run `post4_assemble_sim_results.ipynb` and check its output,
`DGSA_select_params3_dat_files/0_DGSA_select_params3_sim_results.csv` (800 rows: realization, layout_key, npv_MMusd,
dFST_area_sum_km2). Script `check_sim_results.py` (read-only on the data), log `check_sim_results.log`. Result: no problems.

- Rebuilt independently from the case list and the summaries (not with `post_assemble_sim_results`): realization and
  layout key identical in every row, in case order; 4 layouts with one key each; I_dFST identical; NPV equal to within 2
  units of the last digit (5.7e-14 MM$, csv round trip); no empty value.
- Sources: 800 of 800 cases usable in the post1 check, no note in the NPV or area-integral summary, area integral over
  layers 2-22 with noise floor 1e-4 from 2030-01-01 to 2060-01-01 and equal to the sum of the faults, facility cost 90 MM$.
- The 12 porosity-floor reruns (realizations 557, 627, 734) carry the rerun values.
- Recomputed for 12 cases (largest and smallest NPV and I_dFST, plus 8 random): NPV from the stored energy/water profiles
  with the post2 settings (max relative difference 1.5e-16), I_dFST from the sr3 (max 4.8e-10 km2, the csv's 9 decimals).
- One sr3 read failed over Z: in a first run (case 301, h5py "bad symbol table node signature") and read correctly in
  the next; the script now copies each sr3 to the local disk first and records a read error per case.
