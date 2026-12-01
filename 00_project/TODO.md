# TODO

## High Priority

- Local STARS runs on SE3-TS2 (notebook `pre4_local_submit_stars_array.ipynb` or `02_code/scripts/local_submit_stars_array.py`, 03_results/2026-11-20_local_stars_test/): use it for the gen014 time-outs / failed cases instead of Sherlock resubmits if the queue is slow; check the first real batch with `check_GA_results.py`; `.geo` copies (140 MB per case) can be turned off with --no-geo
- Follow-ups of DGSA_select_params3 (done 2026-10-28: 800/800 runs, DGSA redone, `03_results/2026-10-28_dgsa_params3_stacked_block_permutation/`; the -46 % I change of case 216 is explained, the unfloored run was anomalous, `03_results/2026-10-28_params3_failed_cases/`): (pre2 now floors active-cell porosity at 1e-3, 2026-10-28) optional: a repeat of a few low-I cases with tighter timestep/convergence controls to measure the numerical scatter of I_dFST (the signal on weakly loaded faults is a few hundred kPa of field depletion)
- Post-processing that reads injector/producer BHP (well summaries, limit checks) must use the new references (32,101.3 kPa at 2,500 m; 2,000 kPa at 1,000 m) or the layer WELLPRES
- DGSA_select_params: dFST done on Sherlock (797 cases) and added to the DGSA csv; run Steps 3-5 of `post3_delta_FST_from_sr3.ipynb` for its plots
- Injector BHP: candidate rule found (Dutch geothermal protocol: 13.5 kPa/m x depth - 0.1 MPa per C of cooling beyond 40 C; per-well `*TARGET *BHP`), gives 32-38 MPa and a uniform 7.6-8.1 MPa overpressure; needs a human decision, dat generator change and reruns. PRES_init can stay a parameter (no cost; its effect should shrink with the new rule; re-check in the next DGSA)
- Well limits review (`03_results/2026-10-22_bhp_limit_review/`): decide the injector BHP rule (absolute 30 MPa, a fixed overpressure, or a fraction of the total Shmin per well checked against cooling), a producer minimum BHP from a realistic pump setting depth, and adding pumping power cost to the NPV
- Decide whether the injector limit should stay an absolute 30 MPa BHP or be relative to the initial pressure / fracture pressure at each well: with the absolute cap, PRES_init ranks 4th in the DGSA mainly through the injection headroom (`03_results/2026-10-22_dgsa_initial_pressure/`)
- DGSA_select_params: decide on the 3 unusable S04 cases (601, 783 diverged; 687 finished with 15 % mismatch; options in `03_results/2026-10-21_dgsa_failed_cases/README.md`). Optional: run the diagnostic reruns `pre_sim_dat_files/DGSA_diagnostic_dat_files/` (`sbatch submit_diagnostic.sh`) to locate the diverging cells
- post1 check: reconsider the 5 % mismatch rule for DGSA (it flags a physical production shortfall, see FACTS); mark 687 usable if that is wanted
- Sherlock: first successful run of `02_code/scripts/sherlock_post_wrapper.sbatch sherlock_post_check_out_sr3_files.py` (job 48830435 failed on Python 2.7, fixed: python3; make sure `pip install --user h5py pandas numpy tqdm` was done under `ml python/3.12`). Then use it after every batch, chained to the simulation array, and use its md5 list as `reference_md5_list_path` when checking from Windows
- `check_sr3`: transient read errors over Z: survived 3 attempts 1 s apart; consider a longer backoff (e.g. 1, 10, 60 s) or falling back to a local copy after the first failure

- DGSA_select_params: DGSA input table done (`0_DGSA_select_params_DGSA_params_responses.csv`, post7 notebook). Next: run DGSA per layout; confirm the parameter set (22 sampled inputs, derived stress columns excluded; AZ/AC/PV may not reach the property modelling) and decide on the 3 S04 cases (param_id 1, 87, 183)

- GA sim_gen_000: re-extract the energy/water profiles of cases 49, 65 and 81 (incomplete from a bad read) and recompute their NPV; check the other GA generations for single-row profiles

- GA: `ga_run/fault_cells.csv` and the fault distances come from the shifted 2026-07-11 fault file. Regenerate them from `JD_geothermal_coor_faultid_dip_area.npy` and re-evaluate the fault-slip constraint of the GA generations

- NPV: run `post2_calculate_npv.ipynb` (v1.9 assumptions: no flowline) to write the official output (`0_param_clustering_npv_summary.csv` and `0_param_clustering_energy_water_csv/` in `param_clustering_dat_files/`); the check run is in `03_results/2026-10-14_npv_vienna_assumptions/`
- GA: its NPV copy (`well_placement_optimization_GA/ga_simulations/calculate_npv.py` v1.7) still charges the inter-facility flowline (23-44 MM$ per case, larger for spread-out layouts). Switch it to the v1.9 assumptions (or use `post_calculate_npv.py`) and re-evaluate the GA fitness

- Cases 79/175 rerun with a closed boundary (done 2026-10-14, locally with STARS 2024.20). Re-run `post1_check_out_sr3_files.ipynb` so the check summary marks them usable. Optional: rerun both on Sherlock (STARS 2025.20) for consistency; run `case1/165_closed_maxres` (convergence check of the default tolerance)
- `post2_calculate_npv.ipynb` and `pre_make_boundary_test_dats.py`: case list moved to `param_clustering_dat_files/0_param_clustering_case_list.csv`, update the default paths

- Re-copy the 29 damaged sr3 of `sim_gen_000` from Sherlock with checksum verification (list in `03_results/2026-10-12_post2_robust_check/README.md`)
- Use `post2_extract_sim_results_Vienna_h5py.ipynb` for new results. If the Report.exe notebook is still needed: add `02_code/src` to `sys.path`, update Step 0 inputs, check every time step, check all properties in Step 3
- Run `post1_check_out_sr3_files.ipynb` on every new batch of results before post-processing, ideally with an md5 list made on Sherlock (`reference_md5_list_path`)
- Decide whether the 15 sim_gen_000 sr3 with NUL blocks that still read (list in `03_results/2026-10-13_post1_check_sim_outputs/README.md`) may be used; currently `use_case = n`

- After uploading `pre_sim_dat_files/` (dat files, data_gridfiles, data_properties) to Sherlock, compare checksums with the verified copies on Oak
- Check the .out of case 6 (realization 117, 2 active cells with PORO = 0) for zero-porosity warnings

- Do not open/save sampled-parameter csv files in Excel (it rounds to the displayed digits). Rebuild the master with `merge_petrel_and_sampled_parameters` after any re-sampling

- Re-run parameter sampling / CMG dat generation with the new TEMP files (TEMP from TEMPERATURE.GSG since 2026-10-17; earlier simulations used the identical F0000 TEMP, and any dat files made between 2026-10-10 and 2026-10-17 used the every-cell gradient TEMP)

- Set up the repo
- Check whether non-Vienna work (e.g. Sula CCS) used the old (wrong) importance weights from `IS_SH_azi_SH_uniform` and re-weight if needed. The Vienna parameter sets do not use IS weights

- delta CFS: confirm the method choices (slip-direction delta tau, mu = 0.6, reference 2030-01-01, all fault layers or `k_range = (5, 20)`, maximum as objective; `00_project/DECISIONS.md`). The maximum is often in the over-/underburden fault cells (layers 2-3, 22-23), possibly near the geomechanics boundaries
- delta CFS: the frame of the sr3 principal directions is inferred, not documented (x = east, y = north, z = up; the z sign changes the maxima by -60 to +200 %). If certainty is needed: a small STARS model (installed locally) with one cooled or heated block, where the tilt sign is known
- delta CFS / NPV: run `post3_delta_CFS_from_sr3.ipynb` and `post2_calculate_npv.ipynb` to write the official outputs into `param_clustering_dat_files/`
- param_clustering cases 79 and 175 were rerun without the boundary aquifer (the other 190 have it), and `case79.dat.bak` (original) no longer exists. Record the decision (option 2 of `03_results/2026-10-13_failed_cases_79_175/`?) and measure the aquifer's effect on 2-3 good cases

- NSGA-II constraint (stress ratio <= 0.6, no slip in any realization): evaluate it on the representatives plus the highest-ratio sets (86, 12, 82, 81, 11, 55; ratio known from the initial stresses); decide whether the top layer counts (max ratio there); check with near-fault validation layouts whether it can bind (`03_results/2026-10-16_fault_stress_ratio/`)
- NSGA-II objective 2: weighted mean of the max dCFS over the representatives (human preference, 2026-10-16; the best-estimated aggregate)
- Representative sets: k-medoids on NPV + max-over-faults dCFS, no log, is now the default (decided 2026-10-14). Confirm the clustering case ("both" recommended) and n = 20; run `post4_select_representative_sets.ipynb` for the official output. The optimization objective over the 20 sets must use the cluster weights. After the optimization, validate the layouts on all 96 sets and compare with the weighted 20-set objectives (`03_results/2026-10-14_representative_sets/`)

## Medium Priority

- NOTE (sampling reproducibility): `260904_realization_property_filenames.csv` now lists 100 realizations (122, 132, 186, 207 added 2026-10-17). `latin_hypercube_sampling` assigns property files in sorted order, so sampling with the same seed (e.g. 11) from the new list pairs parameter sets with different realizations than the existing 96-realization sets (`master_sampled_params_seed11.csv`, `260904_sampled_parameters_master.csv`, dat sets and simulations made from them). Those sets cannot be regenerated from the new list; keep their files, or re-sample all 100 and treat the result as a new set

- Check in Petrel whether AZ, AC, PV, LOOP reach the property modelling (realization similarity does not depend on them). Ensemble 261027 (542-641): AZ, AC, PMax and PV do show in the porosity (`03_results/2026-10-27_real542_641_extraction_check/`); older ensembles not checked this way
- Check other files copied over `Z:` for NUL blocks (sr3 in `sim_gen_000` done 2026-10-12: 29/200 damaged)

## Low Priority

- `CMG_format_compress` merges values within 1e-8 and writes values < 1e-8 as 0 (`np.isclose` default `atol`); negligible but could pass `atol=0`

- The extraction log records an old output path (`z:\jding\project_OMV_geothermal\...`)
- `IS_SH_azi_SH_uniform` writes `weights` with `fmt='%.4f'`. With ~100 samples the normalised weights are ~0.01, so they keep only 2-3 significant digits
- `02_code/src/pre_sampling.py` is an empty file
