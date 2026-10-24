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
- Well control unchanged (producers follow the injectors, full recycling); rate caps unchanged (10,000 m3/d per well)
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
