# Project State

## Objective

Pre- and post-processing for CMG coupled flow-geomechanical simulations

## Current Status

- check parameter sampling: importance-sampling weight bug fixed (2026-10-08)
- duplicate source files in `02_code/src/` consolidated (2026-10-08)
- 25 skipped FINIT extractions diagnosed: file corruption from copying over `Z:`, not a parser bug (2026-10-09)

## Completed

- Set up the repo
- Fixed the proposal pdf in `IS_SH_azi_SH_uniform` (`02_code/src/pre_parameter_sampling.py`); regression test in `02_code/tests/test_pre_parameter_sampling.py`
- Moved duplicate src files to `02_code/src/delete_src/` and pointed notebook imports at the kept files (see `06_logs/change_log.md`)
- Integrity scan of all FINIT/F0000 files (`03_results/2026-10-09_finit_integrity/`)
- TEMP for all 96 realizations regenerated from the sampled `Temp_grad` (TEMP = Temp_grad * Z + 11, every cell) and verified (`03_results/2026-10-11_temperature_verification/`) (2026-10-10/11)
- Re-extracted the 25 skipped realizations (human ran the notebook). All 96 realizations / 288 property files verified against raw data (`03_results/2026-10-09_property_verification/`)
- Checked the new parameter master `260904_sampled_parameters_master.csv`: sampling correct; the Excel-saved master had 3 columns rounded to 3 significant digits, so it was rebuilt with `merge_petrel_and_sampled_parameters` and passes the QC (`03_results/2026-10-12_parameter_sampling_check/`) (2026-10-12)
- Checked the 192 `param_clustering` dat files (2 GA layouts × 96 parameter sets): all correct (`03_results/2026-10-12_dat_file_check/`) (2026-10-12)
- Checked the post2 robust notebook on example results: import error, outdated inputs, and a silent failure on a damaged sr3 (case14). 29/200 sr3 in `sim_gen_000` damaged; GA NPV not affected (`03_results/2026-10-12_post2_robust_check/`) (2026-10-12)
- h5py sr3 extractor (`post_sr3_to_npy.py` + `post2_extract_sim_results_Vienna_h5py.ipynb`), validated against Report.exe on 17 cases; about 20x faster, and damaged sr3 files raise (`03_results/2026-10-12_sr3_h5py_extractor/`) (2026-10-12)
- post1 check notebook refactored (`post_check_sim_outputs.py`); it now also checks sr3 files (NUL blocks, readability, well data, dates, md5) and writes a per-case `use_case` summary. sim_gen_000: 170 of 200 usable (`03_results/2026-10-13_post1_check_sim_outputs/`) (2026-10-13)
- NPV code checked against the economic model (arithmetic correct; flowline definition open); notebook `post2_calculate_npv.ipynb` set up for this repo and run on param_clustering: 190 NPVs (`03_results/2026-10-13_npv_review/`) (2026-10-13)
- NPV with the Vienna economic assumptions (human decision): no inter-facility flowline, water handling on produced water, heat price without conversion to electricity (`post_calculate_npv.py` v1.9). param_clustering: median NPV 16.2 MM$, 105 of 190 positive; each NPV rises by the old flowline CAPEX, about 31 MM$ (`03_results/2026-10-14_npv_vienna_assumptions/`) (2026-10-14)
- delta CFS on the faults from the sr3 (`post_delta_cfs.py`, `post3_delta_CFS_from_sr3.ipynb`): full stress tensor from the sr3 principal stresses/directions, resolved on each fault cell; max per fault per case for the GA's second objective. param_clustering: fault 1 max 0.13-2.87 MPa (median 0.72), fault 0 0.03-0.35 MPa; correlates with NPV (Spearman 0.86) (`03_results/2026-10-14_delta_cfs/`) (2026-10-14)
- 20 representative parameter sets for the optimization (`post_representative_sets.py`, `post4_select_representative_sets.ipynb`): k-medoids on the objectives (NPV and max-over-faults delta CFS per layout), cases layout1 / layout2 / both; weighted representatives reproduce the ensemble statistics about 3x better than random subsets; "both" recommended (keeps the layout differences); NSGA-II objectives must use the cluster weights (`03_results/2026-10-14_representative_sets/`) (2026-10-14)
- FINIT parser hardened (NUL check, declared-size check, exact keyword match); pre2 notebook (`..._Vienna2.ipynb`) no longer copies files and reads the clean in-repo `raw/pre_Petrel_realizations/` directly (2026-10-09)

- Realization set complete: all 100 realizations (112-211) have PORO/PERMX/TEMP; 122/132/186/207 recovered from GSG files and verified; all 100 are used from now on (2026-10-17)
- TEMP of all 96 realizations re-extracted from TEMPERATURE.GSG (active cells, inactive 0) and verified; replaces the every-cell gradient TEMP (2026-10-17, `03_results/2026-10-17_temperature_from_gsg/`)
- GSG extraction module and notebook (`pre_extract_properties_from_gsg.py`, `pre2_extract_rels_from_gsg_Vienna.ipynb`); failed realizations 122, 132, 186, 207 recoverable (2026-10-17)

- EMV/CAPEX and PES vs surface-facility cost (`post_calculate_npv.py` v1.10, `post2_EMV_PES_vs_facility_cost.ipynb`); param_clustering break-even facility cost 110.8 (layout 1) / 120.3 MM$ (layout 2) (2026-10-20, `03_results/2026-10-20_emv_pes_vs_facility_cost/`)

## Current Work

- GA run01 is at stage3 gen018 (100 parameter sets per layout; gen014 4800 cases, gen015-gen018 3000 cases each = 30 new layouts x 100 sets, submitted as chained arrays of 750). Results of gen014-gen018 checked, all cases usable after reruns of license failures (gen014: 15, gen015: 3) and of gen017 case170 (swapping group targets, fixed dat in `03_results/2026-11-25_GA_gen017_case170_wellctrl/`). Best 100-set mean NPV L00630 (gen016) 194.0 MM$, dominates L00462; L00694 (gen018) 192.4 MM$ is third. Last check: gen018 results, 2026-11-26. Each generation gets a setup check and a results check in `03_results/<date>_GA_gen<NNN>_check/` and `..._results_check/`
- STARS can also run on SE3-TS2 (STARS 2024.20, ERE license pool of 3000, results identical to Sherlock's 2025.20): `02_code/scripts/local_submit_stars_array.py` is a Slurm-array-like local scheduler (throttled, stages to D:, verified copy back), driven from `02_code/notebooks/pre4_local_submit_stars_array.ipynb` (submit detached, watch, stop, resubmit); about 8-10 cases at once on the shared machine (`03_results/2026-11-20_local_stars_test/`) (2026-11-20)
- DGSA_select_params2: new design (seed 968) and template v8 well limits (injectors 12.8 kPa/m referred to 2,500 m, producers 2 MPa at 1,000 m); 800 dat files verified (template match, properties, wells, limits), not yet simulated (2026-10-23)
- Fault stress ratio change (dFST) notebook, module and Sherlock runner ready (`post3_delta_FST_from_sr3.ipynb`); DGSA batch not yet run (2026-10-22)
- DGSA input table for DGSA_select_params (200 parameter sets, 22 parameters, NPV/energy/dCFS of layouts S01-S04): `post4_assemble_DGSA_params_responses.ipynb`, master `261020_DGSA_select_params_sampled_parameters_master.csv` (2026-10-21)
- headless Sherlock runners for the post-processing: `sherlock_post_check_out_sr3_files.py` (done, 800 cases) and `sherlock_post_delta_CFS.py` (new), both via `02_code/scripts/sherlock_post_wrapper.sbatch` (2026-10-21)
- post1 check runs headless on Sherlock (`sherlock_post_check_out_sr3_files.py` + `sherlock_post_wrapper.sbatch sherlock_post_check_out_sr3_files.py`): DGSA_select_params all 800 cases checked (job 48831905), 797 usable, every sr3 intact. The 3 unusable cases (601, 783, 687; all layout S04, tightest realizations) are analysed in `03_results/2026-10-21_dgsa_failed_cases/`; decision pending (2026-10-21)
- The 24 sr3 reported unreadable from Windows (cases 1-400) were transient Z: read errors; confirmed intact by the Sherlock check (`03_results/2026-10-21_dgsa_sr3_read_errors/`)
- process the DGSA_select_params simulation results (800 cases; 1-600 finished on 2026-10-21, 601-800 running). post1 check notebook can now check a selection of cases and merge partial checks into the same summary files (2026-10-21)

## Current Findings

1. Before the fix, the importance weights from `IS_SH_azi_SH_uniform` were wrong:
   - the lower-component proposal density had an operator-precedence error, giving `(1-alpha)/320 - 300`, which is negative;
   - both components divided by the full target width instead of their own width.
   With alpha = 0.9 and proposal_SH_azi_low = 319, the weighted mean SH azimuth was about 319.5 deg instead of the target mean of 310 deg. Any earlier results that used these weights (via `latin_hypercube_and_importance_sampling`) are biased. The sampled parameter values themselves were not affected, only the `q_SH_azi`, `q_SH` and `weights` columns. None of the 15 Vienna parameter sets in `01_data/geothermal_Vienna/raw/pre_sampled_parameters/` has `weights` or `q_*` columns, so the Vienna runs did not use importance sampling. The code comments say it was written for Sula CCS, which may be affected.
2. Only 71 of 100 Petrel realizations (112-211) have extracted properties. 4 failed in Petrel (122, 132, 186, 207) and 25 were skipped during FINIT extraction. The cause is **not the parser**: the parsed copies contained 1 MiB zero-filled (NUL) blocks introduced when copying over the `Z:` SMB mount. All 25 are clean in the original source (`Z:/jding/project_OMV_geothermal/github_geothermal/preCMGsim/data/Vienna_geothermal/Petrel_realizations`) and can be re-extracted. Details: `03_results/2026-10-09_finit_integrity/README.md`.
3. The repo copies in `01_data/geothermal_Vienna/raw/pre_Petrel_realizations/` were corrupted (53 of 96). On 2026-10-09 the human recopied them on Sherlock with `rsync -avc`; a rescan shows all 96 clean (`03_results/2026-10-09_finit_integrity/scan_repo_raw_after_sherlock_recopy.csv`). The 213 extracted property files and `raw/from_Petrel/` are clean.

4. Sampling reproducibility: the property-file list changed from 96 to 100 realizations on 2026-10-17. Existing 96-realization samples (seed 11) cannot be regenerated from the new list; new samples from it are a new set.

## Unresolved Questions

- Initial temperature (F0000 TEMP) was identical in all realizations: Petrel used a fixed 31.5 C/km instead of the sampled `Temp_grad`. Replaced by `pre_generate_temperature.py` (2026-10-10). Any simulations already run with the old TEMP did not include temperature-gradient uncertainty

- Did any non-Vienna work (e.g. Sula CCS) use the old importance weights and need re-weighting?
- Which other files copied over `Z:` may carry NUL blocks? sr3 results are affected (29/200 in `sim_gen_000`); at which step (Sherlock -> Oak transfer?) is unknown

## Next Actions


## Last Updated

2026-12-01

## Last Agent

Claude
