# GA batch GA_run01_stage0_gen000: check of the processed results (2026-11-04)

Batch: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/GA_run01_stage0_gen000_dat_files/` (setup checked in
`03_results/2026-11-03_GA_gen000_check/`). Simulated on Sherlock (job 51014869; case238 had no CMG license and was rerun
as job 51075723), post1 check and area-integrated dFST on Sherlock, NPV (post2) and `sim_results` (post4) in the notebooks.

Run: `python check_GA_gen000_results.py <scratch folder> > check_GA_gen000_results.log` (Anaconda python). Read-only on the
batch; the recomputed NPV summary, profiles and sim_results go to the scratch folder.

## Result: every result correct; `sim_results.csv` lacks the `case_id` column

- Simulations: 280/280 dat, .out, sr3; the last slurm log of every case ends in Normal Termination; check summary: every
  case usable (finished normally, sr3 readable, no NUL blocks, grid output to 2060-01-01, mismatch max 0.84%); sr3 sizes on
  disk = checked sizes; md5 list 280 entries = summary.
- Energy/water profiles: 280, 2030-2060 on 1 January, cumulative non-decreasing, net energy 12.7-112.1 PJ; cases 1-5
  (layout L00001 in the 5 realizations) and 238 re-extracted from the sr3: identical.
- NPV summary: case-list columns unchanged; every case valued over 30 years (NPV -165.0 .. 271.0 MM$, 164 of 280 positive);
  facility 73-96, 90 MM$, no flowline; CAPEX and well length the same within a layout (18.8-20.2 km); the whole summary
  recomputed from the profiles with the post2 Step 0 settings is identical (68 columns).
- Area-integral summary: case-list columns unchanged; every case has a value; layers 2-22, noise floor 1e-4,
  2030-01-01 -> 2060-01-01, fault areas 2.861 / 4.425 km2 and 0 / 2 inactive fault cells, as DGSA_select_params2/3; sum
  and max over the faults consistent; max_FST 0.472-0.495, all below the GA limit 0.6, no tensile cells; cases 1-5 and 238
  recomputed from the sr3 equal the file to its 8 significant digits (`%.8g`).
- `sim_results.csv`: values = the summaries (npv_usd / 1e6, dFST_area_integral_km2, max_FST), rows in case order, layout keys
  from the case list (56, one per layout_id). **No `case_id` column**: the notebook ran (09:19) with a copy of
  `post_assemble_sim_results` imported before the case_id change (2026-11-03 20:24). Rerun with the current module: `case_id`
  first, every other column identical. Fix: restart the kernel of `post4_assemble_sim_results.ipynb` and rerun Steps 0-2.

Corrections to the check itself (first run): `facility_ij` is written `73-96`; `fault<f>_n_cells` counts the active cells
(9156 - 2 inactive = 9154 for fault 1); the area-integral csv has 8 significant digits.

**Update (09:45):** the human reran `post4_assemble_sim_results.ipynb` after a kernel restart. The new `sim_results.csv` (280 x 6, `case_id` first) is byte-identical to the checked rerun; `case_id` and `realization` follow the GA's to_simulate csv row by row, no empty cell. Ready for the GA.
