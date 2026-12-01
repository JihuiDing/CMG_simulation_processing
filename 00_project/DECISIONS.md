# Decisions

## 2026-10-08 set up a new repo

Decisions:
- Set up a new repo to combine pre- and post-processing for coupled CMG simulations
- Set up the repo as suggested by Peng Li
- Check parameter sampling

Reasons:
- Simplify processing
- Effectively use AI
- Make sure parameter sampling is robust

Affected files:
- all

Decision owner:
Human

## 2026-10-08 consolidate duplicate source files

Decisions:
- Keep only the file with the consistent `pre_`/`post_` name for each duplicated module; move the others to `02_code/src/delete_src/`
- `latin_hypercube_sampling` pairs property files with samples in sorted order (first n realizations). This is intentional; do not change it

Reasons:
- Avoid divergent copies of the same code

Affected files:
- `02_code/src/pre_parameter_sampling.py`, `pre_generate_dat_files.py`, `post_CMG2npy_robust.py`
- notebooks importing them (see `06_logs/change_log.md`)

Decision owner:
Human

## 2026-10-10 initial temperature from the sampled gradient

Status: superseded on 2026-10-17 (TEMP from the Petrel TEMPERATURE.GSG files, see below)

Decisions:
- TEMP for every cell (including overburden layers 1-4, underburden 21-23 and inactive cells) = Temp_grad * Z + 11, with Temp_grad sampled per realization in Petrel and Z the cell-centre depth from `JD_geothermal_coor&fault&dip.npy`
- No depth datum offset and no temperature cap
- Implemented as optional step 2 of the pre2 notebook, after the normal extraction (step 1)

Reasons:
- Petrel's F0000 TEMP ignored the sampled `Temp_grad` (fixed 31.5 C/km, capped at 137 C)

Affected files:
- `02_code/src/pre_generate_temperature.py`, `02_code/notebooks/pre2_extract_rels_from_finit_Vienna2.ipynb`

Decision owner:
Human

## 2026-10-12 grid output only at start and end in the GA runs

Decisions:
- `JD_geothermal_base_model_GA.dat` comments out `*DATE 2040` and `*DATE 2050`, so grid results are written only at 2030 and 2060 (well results unchanged)

Reasons:
- Save disk space

Affected files:
- `01_data/geothermal_Vienna/raw/pre_dat_file_templates/JD_geothermal_base_model_GA.dat`; fault slip analysis of these runs has no intermediate times

Decision owner:
Human

## 2026-10-12 extract sr3 results with h5py

Decisions:
- Add a direct h5py extractor for sr3 grid properties (`post_sr3_to_npy.py`) as an alternative to CMG Results Report (Report.exe)
- Keep the npy output format of `post_CMG2npy_robust`

Reasons:
- Report.exe hides sr3 damage (empty rwo, or zeros for a time step); h5py raises
- About 20x faster, no CMG licence or Windows machine needed, full float32 values

Affected files:
- `02_code/src/post_sr3_to_npy.py`, `02_code/notebooks/post2_extract_sim_results_Vienna_h5py.ipynb`

Decision owner:
Human (requested), implemented by Claude

## 2026-10-12 storage precision of extracted results

Decisions:
- Keep float32 for extracted arrays (lossless against the sr3); reject float16 in `post_sr3_to_npy`
- Offer lossless compressed npz output (`file_format='npz'`) to reduce file size

Reasons:
- float16 has 16-32 kPa resolution at the stresses and pressures here, comparable to the stress changes of interest, and overflows above 65504 (STRESMXP reaches 57065 kPa)

Affected files:
- `02_code/src/post_sr3_to_npy.py`, `02_code/notebooks/post2_extract_sim_results_Vienna_h5py.ipynb`

Decision owner:
Human

## 2026-10-14 economic assumptions of the NPV (Vienna)

Decisions:
- No inter-facility flowline: one surface facility, so CAPEX_facilities = fixed facility cost only (`EconParams.inter_facility_flowline = False`, the default)
- Water handling is charged on the produced-water volume
- The energy price is the price of the heat delivered for district heating; no heat-to-electricity conversion (revenue = net thermal energy x price)

Reasons:
- The source study (Ryan's case) had two surface locations connected by a pipeline; the Vienna case assumes a single surface facility, close to the planned Vienna setup
- The surface facilities include a heat exchanger but no electricity generation

Affected files:
- `02_code/src/post_calculate_npv.py` (v1.9), `02_code/notebooks/post2_calculate_npv.ipynb`, `02_code/tests/test_post_calculate_npv.py`
- NPVs computed before 2026-10-14 (including the GA copy `calculate_npv.py` v1.7) include a flowline CAPEX of about 23-44 MM$ per case

Decision owner:
Human

## 2026-10-14 closed boundary for cases 79 and 175

Decisions:
- Cases 79 and 175 (parameter set 79, realization 193) are run with a closed lateral boundary (boundary aquifer removed); the other 190 param_clustering runs keep the original aquifer
- Template v7 (`JD_geothermal_base_model_v7.dat`) = v6 without the aquifer

Reasons:
- The boundary aquifer makes these two runs fail; with a closed boundary they finish
- For the cases that run, the aquifer exchanges < 0.6 % of the injected water and the closed boundary reproduces them (net heat within 0.15 %, fault cells within 10 kPa / 0.8 C / 0.23 MPa); VOLMOD x1e3 changed the near-well results and x1e4 failed

Affected files:
- `processed/pre_sim_dat_files/param_clustering_dat_files/case79.*`, `case175.*`; `raw/pre_dat_file_templates/dat_template_log.csv`

Decision owner:
Human

## 2026-10-14 delta CFS on the faults as the second GA objective

Decisions:
- Second objective of the well-placement optimization: change in Coulomb failure stress on the faults, maximum per fault per simulation (human)
- Read the stresses directly from the sr3 (no npy extraction) (human)
- Method details chosen by Claude, to be confirmed by the human: full effective stress tensor rebuilt from the principal stresses and directions in the sr3 (not principal axes assumed along SH_azi and vertical); per-cell fault orientation; delta tau along the initial shear direction; mu = 0.6; reference = first grid output (2030-01-01); all fault layers (1-23); maximum over cells and times up to 2060-01-01

Reasons:
- The principal directions rotate around the cooled zones; the full tensor captures that, while the existing FSA assumes fixed axes (identical at t0)
- Slip-direction delta tau is the usual Coulomb definition; on the cases checked it equals the magnitude change to within 0.001 MPa

Affected files:
- `02_code/src/post_delta_cfs.py`, `02_code/notebooks/post3_delta_CFS_from_sr3.ipynb`; `03_results/2026-10-14_delta_cfs/`

Decision owner:
Human (objective, sr3 input); Claude (method details, pending confirmation)


## 2026-10-14 representative parameter sets for the NSGA-II optimization

Decisions:
- Select representative parameter sets by clustering the simulated responses; default k-medoids on the optimization objectives (NPV and max-over-faults delta CFS of each layout), z-scores, no log
- Aggregate each NSGA-II objective over the representatives with the cluster weights (cluster size / 96): weighted mean NPV; weighted mean or P90 / CVaR of delta CFS; not the maximum over the representatives
- NPV and delta CFS stay separate objectives (no weights between them)

Reasons:
- With equal weights the representatives are no better than a random subset; the worst case is poorly represented by 20 sets; clustering on the objectives represents them better than on 6 per-fault columns; the log of delta CFS did not help (03_results/2026-10-14_representative_sets/)
- k-medoids and k-means are equally accurate; k-medoids is more stable across seeds

Affected files:
- `02_code/src/post_representative_sets.py`, `02_code/notebooks/post4_select_representative_sets.ipynb`, `02_code/scripts/qc_compare_selection_methods.py`

Decision owner:
Human (k-medoids, objective features, weights, no log); open: clustering case ("both" recommended) and number of sets

## 2026-10-17 initial temperature from the Petrel TEMPERATURE.GSG files

Decisions:
- TEMP of every realization is taken from its `<case>_TEMPERATURE.GSG` (the temperature Petrel writes as Intersect input), extracted with step 1 of `pre2_extract_rels_from_gsg_Vienna.ipynb` with `gsg_property_map = {'TEMP': 'TEMPERATURE'}`
- Active cells get the GSG value; inactive cells are 0, like PORO and PERMX
- This replaces the 2026-10-10 TEMP (Temp_grad * Z + 11 for every cell, step 2 of the pre2 notebooks), which is no longer run

Reasons:
- The GSG temperature is Petrel's own value for each realization. It equals Temp_grad * Z + 11 C with the realization's sampled Temp_grad (checked on 121, 122, 150; max residual 2e-5 C), so the temperature model is unchanged; the source is now Petrel's output rather than a recalculation
- Same active-cell layout and zero fill as the other property files; CMG ignores inactive cells

Affected files:
- `01_data/geothermal_Vienna/processed/pre_properties/*_TEMP.dat` (all 96 regenerated 2026-10-17), `02_code/src/pre_extract_properties_from_gsg.py`, `02_code/notebooks/pre2_extract_rels_from_gsg_Vienna.ipynb`
- Step 2 of the pre2 notebooks (`pre_generate_temperature.py`) would overwrite these files with the every-cell version; do not run it unless the decision changes

Decision owner:
Human

## 2026-10-17 use all 100 realizations (112-211)

Decisions:
- The realization set `JD_geothermal_v3/260904` is complete: all 100 realizations have PORO, PERMX and TEMP in `processed/pre_properties/` (300 files, listed in `processed/pre_property_file_names/260904_realization_property_filenames.csv`)
- Whenever this set is used, all 100 realizations are used, including 122, 132, 186 and 207
- 122, 132, 186 and 207 (Intersect run failed, no FINIT) were extracted from their GSG files; the other 96 PORO/PERMX from FINIT; TEMP of all 100 from TEMPERATURE.GSG

Reasons:
- The four runs failed in Intersect (122: MPI abort), not in the property modelling. Their GSG properties are validated: GSG equals FINIT on 121, and their mean porosity matches their sampled P_mean (within 0.4 residual std)

Affected files:
- `processed/pre_properties/JD_GEOTHERMAL_{122,132,186,207}_*.dat`, `260904_realization_property_filenames.csv`
- `merge_petrel_and_sampled_parameters` (`pre_parameter_sampling.py`): new argument `allowed_not_complete`; pass `[122, 132, 186, 207]` for this ensemble (any other not-Complete realization still raises)
- The sorted property-file list now has 100 realizations, so sampling with the same seed pairs parameter sets with different realizations than the 96-realization master (`260904_sampled_parameters_master.csv`)

Decision owner:
Human

## 2026-10-21 DGSA inputs for DGSA_select_params

Decisions (pending confirmation):
- DGSA parameters are the 22 independently sampled inputs: 9 Petrel ensemble parameters (Temp_grad, P_std, P_mean, AC, Zmin, Zmax, PV, PMax, AZ) and 13 CMG Latin-hypercube parameters. The columns derived from them for the dat files (beta, cos/sin 2beta, sigma_x/y_grad, tau_xy_grad, sigma_*_ref, tau_xy_ref) and the property file names are not DGSA inputs
- Responses per layout: NPV (MM$, 90 MM$ facility cost), net thermal energy (PJ), max dCFS of each fault and over the faults (MPa); since 2026-10-22 also the max increase of the fault stress ratio (dFST) of each fault and over the faults
- Realizations 249, 250, 267, 281, 284, 290, 295, 300, 308, 349, 396, 406, 410, 426, 436, 438 (Petrel RESULT None) are used, as decided on 2026-10-17 for failed Intersect runs (properties from GSG)

Reasons:
- A deterministic function of other inputs is not a separate input; including it would split one effect over several columns
- No sampled parameter pair has |Spearman| >= 0.3, so the inputs can be treated as independent

Affected files:
- `02_code/src/post_dgsa_inputs.py`, `02_code/notebooks/post4_assemble_DGSA_params_responses.ipynb`, `DGSA_select_params_dat_files/0_DGSA_select_params_DGSA_params_responses.csv`

Decision owner:
Claude (parameter and response selection, pending human confirmation); Human (use of the None realizations, 2026-10-17)

## 2026-10-22 second NSGA-II objective: delta FST instead of delta CFS

Decisions:
- The second objective of the well-placement optimization is the maximum increase of the fault stress ratio (dFST = change of |tau| / sigma_n'), not the maximum delta CFS

Reasons:
- dFST needs no friction coefficient (delta CFS depends on the assumed mu = 0.55) and is on the scale of the slip criterion and the FST <= 0.6 constraint
- Both respond to the layout equally (log-variance share 73 % vs 71 %) and rank layouts almost identically (Spearman 0.85-1.00), so the switch changes little else

Affected files:
- `post3_delta_FST_from_sr3.ipynb`, `post_delta_fst.py`; the representative sets (post6) were selected on NPV and delta CFS and should be reselected with dFST (post6 does not yet pass the dFST summary)

Decision owner:
Human

## 2026-10-23 well pressure limits (template v8) and the DGSA_select_params2 design

Decisions:
- Injectors: `*OPERATE *MAX *BHP 32101.3` referred to 2,500 m (`*BHPDEPTH 2500.`, `*BHPGRAD 12.8`): the limit at the first perforation is 101.3 kPa + 12.8 kPa/m x depth (31.8-38.6 MPa at the current injectors), i.e. the Dutch geothermal protocol gradient of 13.5 kPa/m lowered to 12.8 for cooling instead of a per-case cooling term; STARS adds the water column below the first perforation
- Producers: `*OPERATE *MIN *BHP 2000` referred to 1,000 m (`*BHPDEPTH 1000.`, `*BHPGRAD 9.5`): pump intake at 1,000 m with 2 MPa minimum intake pressure (15.4-19.9 MPa at the current producers)
- Well control unchanged (producers follow the injectors, full recycling); rate caps unchanged (10,000 m3/d per well). Superseded the same day: two-way recycling added to v8 (next entry)
- DGSA_select_params2 uses LHS seed 968 (max |Spearman| 0.056 between any CMG parameter and P_mean, 0.130 with Temp_grad) instead of 12 (0.141), to limit leakage of the dominant P_mean effect into other parameters

Reasons:
- An absolute 30 MPa gave 0.6-5.7 MPa of injection headroom depending on well depth (a model artifact that also made PRES_init look sensitive); 12.8 kPa/m gives 7.2-8.1 MPa at every injector and stays below 0.9 x total Shmin
- A 10 MPa producer BHP implied a pump below 1.3-2 km; 2 MPa at 1,000 m is within usual ESP practice
- The reference at 0 m made the injector BHP negative when not at the limit and STARS aborted (50 kPa floor); 2,500 m avoids it with the same limits
- Checks: `03_results/2026-10-22_bhp_limit_review/`, `03_results/2026-10-23_dgsa_seed_scan/`

Affected files:
- `raw/pre_dat_file_templates/JD_geothermal_base_model_v8.dat`, `pre3_generate_sim_files_Vienna.ipynb` (seed 968), `DGSA_select_params2_dat_files/` (800 cases), `DGSA_select_params2_sampled_params_seed968.csv`
- Reported injector BHP in new sr3 files is referred to 2,500 m and producer BHP to 1,000 m: use the layer WELLPRES for pressures at the perforations; `all_wells_summary.py`-type checks of "at the limit" must use 32,101.3 / 2,000 kPa

Decision owner:
Human (limits, gradient, seed); Claude (reference-depth fix, seed scan)

## 2026-10-23 two-way recycling in template v8 (recorded 2026-10-27)

Decisions:
- The injectors also follow the producers: `*WPRODGROUP 'INJ-GRP' *FROM 'PRO-GRP'` and `*GCONI 'INJ-GRP' *RECYCLE *WATER 1.0`, added to `JD_geothermal_base_model_v8.dat` next to the existing producer coupling (`*VRI_GROUP 'PRO-GRP' *FROM 'INJ-GRP'`, `*GCONP *RECYCLE *WATER 1.0`). The field runs at the smaller of the injection and production capacity. Added to v8 in place, not as a v9
- DGSA_select_params2 was regenerated with it (dat files 2026-10-23 18:30; `0_notes.txt` in the folder) before it was simulated: all 800 `.out` files echo `WPRODGROUP`. The earlier one-way runs of the params2 design (39 S04 cases with net injection, up to 31 %) are superseded. DGSA_select_params3 uses the same template

Reasons:
- With the producers following the injectors only, producers pinned at the minimum BHP left the field injecting more than it produced (case 687: 8x its production in year 1). Two-way: case 687 mismatch 0.6 % after 1 year, case 1 unchanged, no oscillation (`03_results/2026-10-23_params2_mismatch/`)
- params2 two-way batch: 797/800 usable, max mismatch 3.96 %; 3 runs diverged in tight realizations (`03_results/2026-10-24_params2_failed_cases/`)

Affected files:
- `raw/pre_dat_file_templates/JD_geothermal_base_model_v8.dat` (its `dat_template_log.csv` entry describes the change), `DGSA_select_params2_dat_files/`, `DGSA_select_params3_dat_files/`
- v8 was edited in place: no copy of the one-way v8 is kept (only `JD_geothermal_base_model_v8.dat` in `raw/pre_dat_file_templates/`), so the one-way params2 runs cannot be regenerated from a template file; dat files made from v8 differ by this block depending on when they were made

Decision owner:
Human

## 2026-10-27 DGSA_select_params3 design

Decisions:
- Realizations: ensemble `JD_geothermal_v5/261027` (542-741, porosity co-kriged on the V4 trend map `03_results/2026-10-26_surface_tradeoff/261026_surface_V4_asymmetric_damage_zones_points`), properties from GSG for all 200, including the 12 Petrel `None` realizations (567, 581, 608, 624, 628, 630, 646, 651, 655, 676, 684, 687), as decided on 2026-10-17
- Petrel parameters: Zmin and Zmax are no longer sampled; 7 continuous Petrel parameters (Temp_grad, P_std, P_mean, AC, PV, PMax, AZ) plus the 13 CMG parameters
- LHS seed 3369: max |Spearman| 0.084 with P_mean, Temp_grad and THEXPCOEF, 0.164 over all pairs (FTM0-SH)
- Template v8 (limits as on 2026-10-23, two-way recycling), layouts S01-S04, 800 cases

Reasons:
- V4 makes good rock coincide with high fault loading near fault1, so NPV and the area-integrated dFST conflict (`03_results/2026-10-26_surface_tradeoff/`)
- The seed limits leakage of the dominant P_mean, Temp_grad and THEXPCOEF effects into other parameters (`03_results/2026-10-27_params3_seed_scan/`)
- Checks: `03_results/2026-10-27_real542_641_extraction_check/` (properties), `03_results/2026-10-27_params3_dat_check/` (dat files)

Affected files:
- `processed/pre_properties/JD_GEOTHERMAL_542..741_*.dat`, `261027_realization_property_filenames.csv`, `DGSA_select_params3_sampled_params_seed3369.csv`, `DGSA_select_params3_dat_files/`
- `post_dgsa_inputs.PETREL_PARAMETERS` lists Zmin and Zmax; the DGSA table of params3 needs the 7-parameter list

Decision owner:
Human (ensemble, trend map, seed); Claude (seed scan)

## 2026-10-26 fault-plane area per cell in the coordinate/fault file

Decisions:
- `processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy` replaces `JD_geothermal_coor&fault&dip.npy` in the active code. Columns 0-5 are unchanged (x, y, z, fault id, dip, dip azimuth); column 6 = fault-plane area per fault cell (m2), a = V / (|nx| dx + |ny| dy + |nz| dz), with the cell sizes from sr3 `GRID/BLOCKSIZE`
- The old file is kept, not renamed: archived notebooks and earlier 03_results use it

Reasons:
- The area-integrated dFST (candidate objective, 03_results/2026-10-26_params2_dfst_area_integral/) needs the area of every fault cell; the grid is identical in every run, so it is computed once
- The fault areas are 3.95 km2 (fault0) and 5.96 km2 (fault1), as in the per-run calculation

Affected files:
- `post1_extract_grid_coor_faultid_dip_area.ipynb` (Step 4 dip and dip azimuth, Step 5 area, Step 6 check), `post_extract_fault_id_and_assemble.py` (`read_petrel_fault_properties`, `add_fault_dip`, `read_block_size`, `add_fault_area`), `post_delta_cfs.py` (`fault_cell_area`; `load_fault_cells` returns `area_m2`), and the default paths of the dCFS/dFST/NPV code, qc scripts and notebooks

Decision owner:
Human (file and name); Claude (area formula)

## 2026-10-28 porosity floor for the failed params3 runs

Decisions:
- Cases 16, 86, 416, 486, 616, 686, 793 of DGSA_select_params3 (realizations 557, 627, 734) are rerun with the porosity of active cells floored at 1e-7 (active cells with phi < 1e-7 set to 1e-7: 55, 34 and 17 cells, of which 18, 5 and 3 were 0)
- Only these three realizations, and only for the rerun; the original PORO files and the 793 finished runs are unchanged (569 and 601, with 2 zero cells each, finished and are not floored)

Reasons:
- The 7 failures are all in the realizations with >= 3 active cells of porosity 0 (sub-1e-8 GSG porosity written as 0 by `CMG_format_compress`), 7 of 12 runs vs 0 of 788 otherwise (`03_results/2026-10-28_params3_failed_cases/`)
- 1e-7 is the smallest round value the property writer keeps, and cells at 1e-8 to 1e-7 exist in finished runs; the added pore volume is negligible and the permeability is already at its floor

Affected files:
- `02_code/scripts/pre_poro_floor_rerun.py`, `pre_sim_dat_files/data_properties_poro_floor/`, the 7 case<N>.dat of `DGSA_select_params3_dat_files/` (failed originals in `0_failed_runs_poro0/`), `0_submit_rerun_poro_floor.sbatch`
- For new ensembles: consider flooring in the extraction (pre2) instead, so no realization gets active zero-porosity cells

Decision owner:
Human (floor and rerun); Claude (floor value)

Update 2026-10-28 (floor 1e-3):
- With 1e-7, 793 finished and the 6 runs of 557 and 627 failed again. Cases 16, 86, 416, 486, 616, 686 are rerun with the floor 1e-3 (human decision): 557: 1454 active cells raised (0.36 % of active cells), 627: 1136 (0.28 %); added pore volume negligible, permeability unchanged. 793 keeps its 1e-7 run.
- Files: `data_properties_poro_floor/JD_GEOTHERMAL_{557,627}_PORO_floor1e-03.dat`, the 6 case<N>.dat, `0_submit_rerun_PORO_floor1e-03.sbatch`; the 1e-7 reruns (dat, outputs, sbatch) in `0_failed_runs_PORO_floor1e-07/`
- Result: all 6 finished with 0 cuts; params3 800/800 usable. Not yet consistent within the three realizations: 793 used 1e-7, and 216, 286, 193, 393, 593 the unfloored files
- Then (human decision) the other 6 runs of these realizations (193, 216, 286, 393, 593, 793) are rerun with 1e-3 too, so all 12 runs of 557, 627, 734 use the same floor (734: 1786 cells, 0.44 %); the replaced runs are kept in `0_finished_runs_poro0/` and `0_finished_runs_PORO_floor1e-07/`
- Result: all 12 runs of 557/627/734 finished with the floor 1e-3; outputs checked (`check_floor_rerun_outputs.py`) and the params3 DGSA redone on 800 runs (outputs replaced, human request). Floor effect on finished runs: NPV <= 1.1 %, I_dFST 0-4 % except case 216 (-46 %)

## 2026-10-28 porosity floor in the extraction (pre2)

Decisions:
- From now on pre2 floors the porosity of active cells at 1e-3 when extracting a realization (`poro_floor` in step 1; `02_code/src/pre_floor_porosity.py`), and logs the number of floored cells per realization
- Applies to new extractions only. The property files of 542-741 and the 788 unfloored params3 runs are not changed or rerun; the 12 floored params3 runs keep their per-case floor files (`pre_poro_floor_rerun.py` stays the tool for batches extracted before this)
- The sampled Petrel parameters (P_mean etc.) stay as sampled; the floor is not a parameter

Reasons:
- Near-zero active porosity from Petrel made 7 of 12 coupled runs of realizations 557/627/734 fail and gave one finished run an anomalous energy budget that changed its fault loading by half (`03_results/2026-10-28_params3_failed_cases/`); the floor 1e-3 fixed all of them, 1e-7 did not
- 1e-3 changes at most 0.4 % of the active cells of a realization (0 in the median realization of 261027), adds negligible pore volume and does not change the flow (permeability there is at Petrel's 1e-5 md floor)
- The other 788 params3 runs have at most 180 active cells below 1e-4 and normal energy budgets, so rerunning them would change nothing measurable

Affected files:
- `02_code/src/pre_floor_porosity.py` (new), `02_code/tests/test_pre_floor_porosity.py` (new), `02_code/notebooks/pre2_extract_rels_from_gsg_Vienna.ipynb` (step 1b, `poro_floor`)

Decision owner:
Human (add the step); Claude (value 1e-3, placement in pre2)

## 2026-11-02 reduced parameters for the GA batch

Decisions:
- GA batch (`pre3_generate_sim_files_Vienna_GA.ipynb`, prefix `GA_params_all` since the human's Step 2 rerun of 2026-11-02, first `GA_params`): P_mean and Temp_grad vary through Petrel realizations 742-841 (variogram and seed fixed in Petrel: PMax 3000 m, AC 0.35, PV 55 m, AZ 180 deg, P_std 0.015); PR U(0.2, 0.4) and THEXPCOEF U(6e-6, 1.1e-5) sampled (LHS, seed 5253, 100 sets, one per realization); everything else fixed: KVKH 0.1, PRES_init 24500 kPa, FTM0 = FTM1 = 0.1, HCAP 2.71e6 J/m3-C, THCOND 2.652e5 J/m-day-C, E 32.5 GPa, effective SH -8.68, Sh -5.25, Sv -13.09 MPa/km, SH_azi 160 deg
- Stress base values at the conservative corner (highest initial stress ratios). Update 2026-11-02 (human): SH_azi 160 deg instead of the table's 178, the worst azimuth for fault1 (predicted initial max FST 0.471, fault0 0.403), since fault1 is the fault loaded in operation

Reasons:
- DGSA on params3: NPV and I_dFST are sensitive to P_mean, Temp_grad, THEXPCOEF and PR only (plus the layout); the stress state sets the initial FST but acts on all layouts alike (03_results/2026-10-30_params3_max_fst/), so it is fixed at a conservative value for the FST <= 0.6 constraint
- Seed 5253: all correlations among the four varying parameters' sampled pairs within +-0.02 (03_results/2026-11-02_GA_seed_scan/)
- Note: at these gradients the predicted 2030 maximum FST is 0.437 (fault0) / 0.458 (fault1); fault1 would reach 0.471 at SH_azi about 160 deg (same folder)

Affected files:
- `02_code/notebooks/pre3_generate_sim_files_Vienna_GA.ipynb` (new), `02_code/src/pre_parameter_sampling.py` (`fixed_params`), `processed/pre_parameter_sampling/GA_params_all_sampled_params_seed5253.csv` (was `GA_params_...`)

Decision owner:
Human (parameters and values); Claude (seed, implementation)
