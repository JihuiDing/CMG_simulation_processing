# change log

## 2026-10-08 (Claude)

### Fix: importance-sampling proposal pdf
- `02_code/src/pre_parameter_sampling.py`, `IS_SH_azi_SH_uniform`: `q_SH_azi` and `q_SH` now use each mixture component's own width:
  `alpha/(high - proposal_low)` and `(1-alpha)/(proposal_low - low)`.
  Before, the code divided by the full target width, and the lower `q_SH_azi` branch had a precedence bug (`(1 - alpha) / target_SH_azi_high-target_SH_azi_low`).
- Added `02_code/tests/test_pre_parameter_sampling.py`: checks the proposal pdf, and checks that the weighted estimates recover the target U(300,320) and U(16.2,19.8). It passes on the fixed code and fails on the old code. Run: `python -m pytest 02_code/tests`.

### Duplicate source files moved to `02_code/src/delete_src/`
| moved | kept | note |
|---|---|---|
| `pre_parameter_sampling.py` (Jul 22) | `pre_parameter_sampling.py` (content of `parameter_sampling.py`, Sep 28) | old version added a `data_properties/` prefix to property file names; newer version (used by the notebooks) does not |
| `generate_dat_files.py` | `pre_generate_dat_files.py` | whitespace / line-ending differences only |
| `pre_generate_dat_files2.py` | `pre_generate_dat_files.py` | identical to `generate_dat_files.py` |
| `CMG2npy_robust.py` | `post_CMG2npy_robust.py` | kept version is newer; adds `dtype` to `CMG_rwo2npy` (backward compatible) |

Notebook imports updated to the kept modules (function names unchanged):
`pre3_generate_sim_files_Vienna.ipynb`, `pre3_generate_sim_files_Vienna_GA.ipynb`, `post2_extract_sim_results_Vienna_robust.ipynb`, `nb2_extract_sim_results_Vienna_robust.ipynb`.

## 2026-10-09 (Claude)

### FINIT extraction: integrity checks, no copy step
Originals archived before editing:
- `02_code/src/delete_src/261009_pre_extract_properties_from_finit.py`
- `02_code/notebooks/delete_notebooks/261009_pre2_extract_rels_from_finit_Vienna.ipynb`

`02_code/src/pre_extract_properties_from_finit.py` (same signature, plus an optional `check_integrity=True`):
- raises `ValueError` if the file contains NUL bytes (new helper `check_file_integrity`)
- checks each array against the size declared in its header. Before, the parser read the size but never used it, and stopped silently at the first non-numeric token
- matches section names exactly. Before, it used substring matching, so `'PORO` would also match e.g. `'POROV'`
- raises on a missing keyword, a duplicated section, a non-numeric value, or NaN/Inf
- accepts the `D` exponent of DOUB arrays
- returned arrays are unchanged (float64)

`02_code/notebooks/pre2_extract_rels_from_finit_Vienna.ipynb`:
- removed the step that copied FINIT/F0000 files into a separate folder; files are now read from each realization folder. This also pairs FINIT and F0000 by folder, not by sorted position
- default input is the clean original source, `Z:/jding/project_OMV_geothermal/github_geothermal/preCMGsim/data/Vienna_geothermal/Petrel_realizations`
- new inputs `case_list` and `skip_existing` (default True, so existing property files are not overwritten); messages are appended to a log file
- imports and paths updated to this repo (`pre_`-prefixed modules, `01_data/geothermal_Vienna/...`); outputs cleared

Verification:
- `02_code/tests/test_pre_extract_properties_from_finit.py`: 8 tests on synthetic files, all pass
- notebook step run on real files, with output in a scratch folder: 112 output is byte-identical to the existing `processed/pre_properties/JD_GEOTHERMAL_112_*.dat`; 125 (previously skipped) extracts; 122 is reported as missing; repo raw 209 is rejected as corrupted
- (later, 2026-10-09) default `realizations_folder_path` of `pre2_extract_rels_from_finit_Vienna.ipynb` changed to the in-repo `01_data/geothermal_Vienna/raw/pre_Petrel_realizations`, which was recopied on Sherlock and verified clean. Tested on 125: output is byte-identical to the extraction from the `preCMGsim` copy.

## 2026-10-10 (Claude)

### TEMP from the sampled temperature gradient
- New `02_code/src/pre_generate_temperature.py`:
  - `load_temp_gradients`: reads `Temp_grad` per realization from the Petrel sampled-parameter csv
  - `load_cell_depths`: depths from `JD_geothermal_coor&fault&dip.npy`, flipped back to Petrel order so they can be indexed with ACTID
  - `temperature_from_gradient`: `TEMP = Temp_grad * (Z + depth_offset) + temp_surface`
- `pre2_extract_rels_from_finit_Vienna.ipynb`: TEMP is now calculated from the realization's `Temp_grad`, with `temp_surface = 11` and `depth_offset = 0`, instead of being read from F0000. Each realization's gradient and TEMP range are written to the log. PORO/PERMX are unchanged.
- Tests: `02_code/tests/test_pre_generate_temperature.py` (3 tests); all 13 tests pass.
- Checks:
  - Depth ordering: Petrel's F0000 TEMP fits the ACTID-ordered depths exactly (max residual 1.3e-5 C).
  - Notebook cell run on 112, 122 and 209 into a scratch folder: PORO/PERMX are byte-identical to the existing files, and TEMP equals `Temp_grad * Z + 11` exactly, computed independently from the CMG-ordered coordinates. 122 is skipped (no FINIT).
- Not yet run on the real folder. To replace the 96 existing F0000-based TEMP files, run the notebook with `skip_existing = False`.
- (later, 2026-10-10) Restructured, as requested by the human:
  - pre2 step 1 again extracts TEMP from F0000, as before.
  - New optional step 2 replaces the TEMP files with `TEMP = Temp_grad * Z + 11`, calculated for every cell (no active-cell check, no FINIT needed), rounded to 4 decimals (`decimals` input). It processes the realizations that have a PORO file.
  - Step 3 is the file-name list.
  - `pre_generate_temperature.py` simplified: `load_cell_depths` returns all cells in the CMG order of the property files, and `depth_offset` was removed.
  - Checks: step 1 output for 112 is byte-identical to the existing PORO/PERMX/TEMP. Step 2 TEMP for 112 and 209 matches `Temp_grad * Z + 11` in all 792,856 cells to within the rounding (5e-5 C). Step 2 takes about 70 s per realization (CMG_format_compress), about 2 h for 96. All 13 tests pass.

## 2026-10-11 (Claude)
- The human kept `pre2_extract_rels_from_finit_Vienna2.ipynb` (identical copy of the restructured notebook). The original was moved to `02_code/notebooks/delete_notebooks/261011_pre2_extract_rels_from_finit_Vienna.ipynb`.
- Added `02_code/scripts/qc_verify_temperature.py`. All 96 regenerated TEMP files verified (`03_results/2026-10-11_temperature_verification/`).

## 2026-10-12 (Claude)
- Added `02_code/scripts/qc_verify_sampled_parameters.py` (read-only QC of a sampled-parameter master csv). Results: `03_results/2026-10-12_parameter_sampling_check/`
- New `merge_petrel_and_sampled_parameters` in `02_code/src/pre_parameter_sampling.py`: joins the Petrel ensemble csv to the LHS output by the realization number in `PORO_file` (not by position), drops `LOOP`, reads/writes values as text so no digits change, and raises on a missing or not-Complete realization. 2 tests added; all 15 tests pass.
- `processed/pre_parameter_sampling/260904_sampled_parameters_master.csv` rebuilt with this function. The Excel-saved version (HCAP_res, THEXPCOEF, E_kPa rounded to 3 significant digits) moved to `processed/pre_parameter_sampling/delete_files/261012_excel_260904_sampled_parameters_master.csv`. Same 96 rows and 37 columns in the same order; the CMG columns are now the exact text of `master_sampled_params_seed11.csv` and the Petrel columns have full precision (before, 9 significant digits). The QC script passes: all 13 LHS parameters fill 96/96 strata.

### h5py sr3 extractor (2026-10-12)
- New `02_code/src/post_sr3_to_npy.py`: reads grid properties straight from the sr3 (HDF5) with h5py, no CMG software. Same npy output as `post_CMG2npy_robust` (`caseN_PROP.npy`, shape (n_i, n_j, n_k, n_times), zeros in inactive cells, output units of the run), plus `caseN_times.csv`. Checks every time step (property present, one finite value per active cell, grid shape, active count); md5-verified local copy option; retries on read errors; all properties of a case are read before any npy is written.
- New notebook `02_code/notebooks/post2_extract_sim_results_Vienna_h5py.ipynb` (same structure as the robust notebook; Step 2 checks the shapes of all properties). Defaults point to the example results.
- New tests `02_code/tests/test_post_sr3_to_npy.py` (6); all 21 tests pass.
- New scripts: `02_code/scripts/qc_scan_sr3_integrity.py`, `qc_run_post2_extraction.py`, `qc_verify_sr3_extractor.py`
- Validation against Report.exe: `03_results/2026-10-12_sr3_h5py_extractor/`
- (later, 2026-10-12) `post_sr3_to_npy`: static properties (`STATIC_PROPERTIES`: PERMI, PERMJ, PERMK, POROS, MODBVOL), written at the first time only, are extracted with one time step, as in Report.exe (checked on case1). Before, they raised. Notebook Step 2 leaves them out of the time-step comparison. 7 tests; all 22 pass.
- (later, 2026-10-12) `post_sr3_to_npy`: `check_dtype` rejects float16 (16-32 kPa resolution at these stresses, overflow above 65504) and non-float types; new `file_format='npz'` (compressed, lossless, 2.4x smaller on case1) and `load_extracted` (reads npy or npz). Notebook: `file_format` input in Step 0, dtype/format checked once in Step 1, Step 2 uses `load_extracted`. 10 tests; all 25 pass.

## 2026-10-13 (Claude)

### post1 check notebook refactored, sr3 check added
- Original archived: `02_code/notebooks/delete_notebooks/261013_post1_check_out_files.ipynb` (the human had renamed `check_out_files.ipynb` to `post1_check_out_files.ipynb`).
- New `02_code/src/post_check_sim_outputs.py`:
  - .out functions moved unchanged from the notebook (`analyze`, `find_case_files`, `flag_cases`, ...), plus `check_out_files` (the notebook's loop). It reproduces `sim_gen_000/0_out_summary.csv` exactly for all 200 cases.
  - new sr3 checks: `check_sr3` / `check_sr3_files` (NUL blocks, md5, grid properties read with `post_sr3_to_npy.sr3_to_npy`, well time series, grid-output dates; retries, optional md5-verified local copy), `write_md5_list` / `read_md5_list` (md5sum format)
- `02_code/notebooks/post1_check_out_sr3_files.ipynb` rewritten in the pattern of the other notebooks (Step 0 inputs; a header and explanation per step): .out check, .out flags, sr3 check, optional md5 comparison or md5 list, combined summary with `use_case` y/n and reasons. Outputs `<name_prefix>_out_summary.csv`, `_sr3_check.csv`, `_sr3_md5_list.txt`, `_sim_check_summary.csv` in `processed/post_sim_checks/`.
- `02_code/scripts/qc_scan_sr3_integrity.py` now calls `check_sr3_files` (the scan logic exists once). Its csv columns changed; the 2026-10-12 scans were made with the earlier version.
- New tests `02_code/tests/test_post_check_sim_outputs.py` (6).
- (later, 2026-10-13) notebook renamed to `02_code/notebooks/post1_check_out_sr3_files.ipynb` (human request).

### NPV notebook set up for this repo (2026-10-13)
- Originals archived: `02_code/src/delete_src/261013_calculate_npv.py`, `02_code/notebooks/delete_notebooks/261013_post2_calculate_npv.ipynb`.
- `02_code/src/calculate_npv.py` renamed to `post_calculate_npv.py` (v1.8): `load_grid` accepts grids with more than 4 columns (uses x, y, z, fault id), so the repo's `JD_geothermal_coor&fault&dip.npy` works; `evaluate_folder` has `skip_cases` (case -> reason) and writes an `npv_note` column (why a case has no NPV). Economics unchanged: on the sim_gen_000 inputs the output equals `0_npv_summary.csv` on all 65 original columns.
- `02_code/src/extract_energy_water_from_sr3.py`: new `extract_case_checked`, which re-reads a case whose annual table does not reach the last 1 January of the run (sim_gen_000 cases 49, 65 and 81 had been written as single 2030 rows; re-reading gives full 2030-2060 tables). Existing functions unchanged.
- `02_code/notebooks/post2_calculate_npv.ipynb` rewritten in the pattern of the other notebooks: repo paths, `sys.path`, Step 1 inputs + check summary (`use_case = n` skipped), Step 2 energy/water extraction from sr3, Step 3 NPV, Steps 4-7 statistics, plots, by-layout table, layout map. Outputs in `processed/post_npv/`.
- New tests `02_code/tests/test_post_calculate_npv.py` (3).

## 2026-10-14 (Claude)
- New `02_code/src/pre_generate_boundary_volmod.py` and `02_code/scripts/pre_make_boundary_test_dats.py`: pseudo-infinite lateral boundary (*VOLMOD on the outer ring of active reservoir blocks) replacing *AQUIFER *BOUNDARY. Generated two include files in `processed/pre_sim_dat_files/data_gridfiles/` and 7 test dat files in `processed/pre_sim_dat_files/boundary_test_dat_files/`. New tests (4).

### NPV: Vienna economic assumptions (2026-10-14)
- `02_code/src/post_calculate_npv.py` v1.9: new `EconParams.inter_facility_flowline` (default `False`): flowline length and CAPEX are 0 with one surface facility; `True` gives the v1.8 flowline (facility -> well map-view distances). CLI flag `--inter-facility-flowline`. Module docstring, `EconParams` and `evaluate_case` docstring state the assumptions: no flowline, water handling on produced water, energy price = heat price for district heating (no conversion to electricity). The water and energy calculations are unchanged (they were already produced-water and net-heat based).
- `02_code/notebooks/post2_calculate_npv.ipynb`: introduction and conventions table give the three assumptions (open flowline question removed); Step 0 `params = EconParams(inter_facility_flowline=False)` plus a print of the assumptions; Step 4 "break-even heat price"; Step 7 text (lines are well paths, no flowline). Outputs still cleared.
- `02_code/tests/test_post_calculate_npv.py`: hand-computed NPV with no flowline, net heat (produced - re-injected) and produced water only; new test for `inter_facility_flowline=True`. All 39 tests pass.
- Run on param_clustering: `03_results/2026-10-14_npv_vienna_assumptions/`
- (later, 2026-10-14) `post2_calculate_npv.ipynb` writes its outputs into the dat/sr3 folder (`save_folder_path = sim_results_folder_path`) instead of `processed/post_npv/`, with a `0_` prefix so they list first: `0_<name_prefix>_npv_summary.csv` and `0_<name_prefix>_energy_water_csv/` (human request)
- (later, 2026-10-14) Case list moved into its simulation batch folder (human request): `processed/pre_sim_dat_files/param_clustering_case_list.csv` -> `processed/pre_sim_dat_files/param_clustering_dat_files/0_param_clustering_case_list.csv` (renamed on the same share; md5 `95fbf673af0bc35abf46f2e7a30b0cfc` unchanged). `pre3_generate_sim_files_Vienna_GA.ipynb` now writes `0_<name_prefix>_case_list.csv` into the dat folder (`dat_folder_path`, created first); `post2_calculate_npv.ipynb`, `qc_verify_dat_files.py` and `qc_verify_sim_include_files.py` read it from there. Earlier results READMEs (e.g. `03_results/2026-10-12_dat_file_check/`) refer to the old location.

### delta CFS on the faults, from the sr3 (2026-10-14)
- New `02_code/src/post_delta_cfs.py`: reads STRESMXP/STRESINT/STRESMNP and MXSTRDIR*/MNSTRDIR* directly from each sr3 (`post_sr3_to_npy.sr3_to_npy`, every grid time checked; retries, optional md5-verified local copy), rebuilds the effective stress tensor of every fault cell, resolves it on the cell's fault plane (normal from the per-cell dip and dip azimuth of `JD_geothermal_coor&fault&dip.npy`), and computes delta CFS = delta tau - mu delta sigma_n' relative to the first grid output. Functions: `load_fault_cells`, `fault_normals`, `stress_tensors`, `resolve_on_plane`, `delta_cfs`, `read_fault_stress`, `fault_max_table`, `delta_cfs_case`, `summarize_cases`.
- New notebook `02_code/notebooks/post3-5_delta_CFS_from_sr3.ipynb` (pattern of the other notebooks): Step 0 inputs, Step 1 fault cells / case list / check summary (`use_case = n` skipped), Step 2 per-case `case<N>_dCFS.csv` (max delta CFS per fault and grid time, its cell, delta tau and delta sigma_n' there, p99/mean/min), Step 3 summary one row per case (`0_<name_prefix>_dCFS_summary.csv`), Step 4 plots (incl. NPV vs max delta CFS if the NPV summary exists), Step 5 map of one case. Outputs in the dat/sr3 folder: `0_<name_prefix>_dCFS/` and `0_<name_prefix>_dCFS_summary.csv`.
- New tests `02_code/tests/test_post_delta_cfs.py` (6); all 45 tests pass.
- New script `02_code/scripts/qc_verify_delta_cfs.py` (frame of the direction vectors, z sign, t0 against `FSA_stress_based_per_cell`, sensitivity).
- Results: `03_results/2026-10-14_delta_cfs/`
- (later, 2026-10-14) `post_delta_cfs.py`: `start_date` option (reference date of delta CFS and of the slip direction; default None = first grid output, the start of the run); new `grid_dates`, `start_index`; `delta_cfs(ref_index=)`, `fault_max_table(ref_index=)`; per-case tables and summary get a `start_date` column. Docstring: frame evidence, dip-azimuth check, signs that do not matter. Notebook `post3-5_delta_CFS_from_sr3.ipynb`: `start_date` in Step 0; Step 2 reuses an existing table only if its `start_date` matches (tables without the column are recomputed). Tests: n vs -n, start date (8 tests; all 47 pass). Checked by two notebook runs (`03_results/2026-10-14_delta_cfs/README.md`).

### Representative parameter sets (2026-10-14)
- New `02_code/src/post_representative_sets.py`: `assemble_params_responses` (one row per parameter set: sampled Petrel + CMG parameters from the master, joined on PORO_file and checked against the case list, then NPV and max delta CFS per fault for each layout), `response_columns`, `scaled_features` (z-scores, optional log10 and column weights, rounded to 1e-10), `cluster_representatives` (k-means, representative = member closest to the centre, weight = cluster size / n; single thread, which is about 400x faster on Windows/MKL), `ensemble_stats`, `weighted_quantile`, `representativeness`, `random_subset_errors`.
- New notebook `02_code/notebooks/post6_select_representative_sets.ipynb`: Step 1 `0_<name_prefix>_params_responses.csv`; Step 2 `0_<name_prefix>_representatives_<case>.csv` for the cases layout1 / layout2 / both and `0_<name_prefix>_cluster_labels.csv`; Step 3 `0_<name_prefix>_representativeness.csv` and the differences between layouts; Step 4 plots. Outputs in the dat/sr3 folder.
- New tests `02_code/tests/test_post_representative_sets.py` (3); all 50 tests pass.
- Results: `03_results/2026-10-14_representative_sets/`
- (later, 2026-10-14) New `02_code/scripts/qc_compare_selection_methods.py` (read-only): k-means / k-medoids / Ward, 6 response features or objective features (NPV, max-over-faults dCFS), with and without log10 dCFS, cluster vs equal weights, against random subsets, for NSGA-II-type objectives (mean NPV; mean, P90, max dCFS; and the layout differences). Output in `03_results/2026-10-14_representative_sets/`.
- (later, 2026-10-14) `post_representative_sets.py`: k-medoids (`kmedoids`, PAM) as the default method of `cluster_representatives` (`method='kmedoids' | 'kmeans'`, `n_init` default 20 / 100); new response column `dCFS_max_MPa_L<l>` and response groups ('npv', 'dCFS_max', 'dCFS_faults'; `OBJECTIVES`). Notebook defaults `responses = ('npv', 'dCFS_max')`, `method = 'kmedoids'`, NSGA-II guidance. Tests: both methods, PAM against brute force (52 pass). `qc_compare_selection_methods.py` asks for the per-fault columns explicitly. Results: `03_results/2026-10-14_representative_sets/` (v1 files moved to `v1_kmeans_6features/`).

### 2026-10-15 (Claude)
- `post_representative_sets.py`: new `weighted_cvar(x, w, alpha)`; test added (53 pass). New read-only script `02_code/scripts/qc_compare_risk_measures.py` (mean, P80, P90, CVaR70/80/90 of max dCFS from weighted representatives vs random subsets). Output and discussion in `03_results/2026-10-14_representative_sets/`.
- (2026-10-15) `post6_select_representative_sets.ipynb` (human request): Step 4 CDF plot as a grid (rows = layouts, columns = responses) instead of one row; new Step 5: metric MDS of the scaled clustering features per clustering case (members coloured by cluster, lines to their representative, stars sized by weight, Kruskal stress-1 in the title; param_clustering: stress 0.006 / 0.002 / 0.052 for layout1 / layout2 / both). Edited in place: the other cells and their outputs are unchanged. Executed end to end (save folder redirected), no errors.
- (2026-10-15) `post6_select_representative_sets.ipynb` (human request): the CDF figure (Step 4) and the MDS figure (Step 5) use at most two columns (CDF: one row per response, one column per layout). Edited in place, only these two cells changed (outputs cleared); executed end to end (save folder redirected), no errors.

### 2026-10-16 (Claude)
- New read-only script `02_code/scripts/qc_fault_stress_ratio.py`: max fault stress ratio |tau| / sigma_n' (no cohesion) per case and fault at the first and last grid output, from the sr3 (via `post_delta_cfs`). Run on the 192 param_clustering cases: `03_results/2026-10-16_fault_stress_ratio/`.

## 2026-10-17 (Claude)
### Extract properties from Petrel GSG files
- New `02_code/src/pre_extract_properties_from_gsg.py`:
  - `read_gsg` parses the GSG layout strictly (tag, byte-order mark, `PROP` section, name, type tag, count, float32 values, `CASE_PROPS` trailer). It raises on a wrong count, a truncated file, a missing trailer, NaN/Inf, or a run of >= 4096 zero bytes (zero-filled block). It returns float64, by default the shortest decimal of each float32 (0.001, not 0.0010000000474974513).
  - `extract_properties_from_gsg` reads `<case>_<GSG name>.GSG` for a keyword map, e.g. {'PORO': 'POROSITY', 'PERMX': 'PERM_I'}.
- New notebook `02_code/notebooks/pre2_extract_rels_from_gsg_Vienna.ipynb`, same layout as `pre2_extract_rels_from_finit_Vienna2.ipynb`:
  - step 1: GSG extraction, with ACTID from the FINIT of a complete realization (112)
  - step 2 (optional): TEMP from the gradient (same cell as the finit notebook)
  - step 3: file names
- Tests: `02_code/tests/test_pre_extract_properties_from_gsg.py` (7 tests on synthetic GSG files). All 60 tests pass.
- Checks (output in a scratch folder only; nothing written to `processed/`):
  - 121 from GSG matches its existing FINIT-based files to within 1e-7 relative, with the same active cells.
  - 122 output is byte-identical to the manual decode of 2026-10-16.
  - 122, 132, 186 and 207 all extract. Their reservoir mean PORO is within 0.4 residual std of the value predicted from their own P_mean.
  - Step 2 runs on 122.
- (later, 2026-10-17) The human regenerated all 96 TEMP files from TEMPERATURE.GSG (GSG notebook step 1, TEMP only). Verified with the new `02_code/scripts/qc_verify_temperature_gsg.py`: all pass, active cells equal the GSG exactly, inactive cells are 0 (`03_results/2026-10-17_temperature_from_gsg/`). `DECISIONS.md`: the 2026-10-10 every-cell TEMP decision is marked superseded, and a 2026-10-17 entry was added.
- (later, 2026-10-17) The human added 122, 132, 186, 207 (GSG notebook: PORO, PERMX, TEMP) and regenerated `260904_realization_property_filenames.csv` (300 names, 100 realizations). All checked, see `03_results/2026-10-16_realization_122_from_gsg/README.md`. `DECISIONS.md`: use all 100 realizations from now on.
- (later, 2026-10-17) `merge_petrel_and_sampled_parameters`:
  - new argument `allowed_not_complete` (realization numbers accepted although their Petrel RESULT is not Complete; pass [122, 132, 186, 207] for 260904). Other not-Complete realizations still raise.
  - new check: every merged realization must have all its Petrel parameter values.
  - inputs read with `keep_default_na=False, na_values=['']`, so the text `None` (RESULT of a failed run) is kept instead of becoming an empty field.
  - 3 tests added; all 63 pass.
  - Checks: the existing 96-realization master rebuilt with the new code is byte-identical to `260904_sampled_parameters_master.csv`; a 100-realization merge gives 100 rows (96 Complete, 4 None).
  - Note added to TODO/PROJECT_STATE: samples from the 100-realization list are not reproducible against the 96-realization sets.

## 2026-10-20 (Claude)
### EMV/CAPEX and PES vs surface-facility cost
- `02_code/src/post_calculate_npv.py` v1.10:
  - `npv_at_facility_cost`: NPV of each case of an NPV summary at another fixed facility cost, exact (CAPEX + O&M PV both scale with the cost); raises if the summary has a flowline.
  - `emv_pes_vs_facility_cost`: per group (default `layout_id`) and cost: EMV (mean NPV), CAPEX, EMV/CAPEX, PES (fraction NPV > 0), counts; cases without an NPV are left out and counted.
  - `plot_emv_pes_vs_facility_cost`: two panels against the cost, one line per group.
- New notebook `02_code/notebooks/post2-1_EMV_PES_vs_facility_cost.ipynb` (inputs: NPV summary, list of facility costs; outputs `0_<prefix>_emv_pes_vs_facility_cost.csv/.png`, break-even cost per layout).
- Tests: 2 added to `test_post_calculate_npv.py`; all 65 pass. Exactness checked against full `evaluate_folder` re-runs at 80 and 250 MM$ (192 cases, max difference 1.5e-7 $). Check run: `03_results/2026-10-20_emv_pes_vs_facility_cost/`.
- (later, 2026-10-20) `plot_npv_cdf` in `post_calculate_npv.py` (empirical NPV CDF per layout at one facility cost, EMV marked, EMV/PES in the legend), and Step 3 of `post2-1_EMV_PES_vs_facility_cost.ipynb` (input `cdf_facility_cost_usd`, output `0_<prefix>_npv_cdf_facility_<cost>MM.png`). The existing notebook cells and outputs were kept. 1 test added; all 66 pass.

## 2026-10-21 (Claude)
### post1 check: select which cases to check, merge partial checks
Purpose: check the finished cases of a batch (DGSA_select_params: cases 1-600 done, 601-800 still running) while the rest are still running.
- `02_code/src/post_check_sim_outputs.py`:
  - `parse_cases(cases)`: None (all), ints / `'<N>'` / `'case<N>'` strings / ranges, or a csv path with a `case` column -> sorted `case<N>` names.
  - `find_case_files(..., cases=None)` and `check_out_files(..., cases=None)` restrict the check to the selection; selected cases without a .out file are printed.
  - `save_csv(df, path, update_existing)`: with `update_existing`, rows of the checked cases replace their rows in an existing csv and the other rows are kept, sorted by case number.
  - `write_md5_list(..., update_existing)`: same for the md5 list.
- `02_code/notebooks/post1_check_out_sr3_files.ipynb`: Step 0 inputs `cases_to_check` (default None = all) and `update_existing_csv` (default True); Steps 1, 3, 4, 5 use them. Step 3 also limits the "sr3 without .out" search to the selection. Defaults reproduce the old behaviour except that existing summary files are merged instead of overwritten (set `update_existing_csv = False` to overwrite).
- Tests: 3 added to `test_post_check_sim_outputs.py`; all 69 pass. The notebook code was run on DGSA cases 1-5 and then 2, 6-8 (outputs in a scratch folder): the second run kept the rows of 1, 3-5, re-checked 2 and added 6-8; all 8 usable (2 grid-output times, as in param_clustering).
- (later, 2026-10-21) `post1_check_out_sr3_files.ipynb`: Steps 1 and 2 (.out check and flagging) merged into Step 1; the later steps are renumbered 2-4. `check_out_files` got a tqdm progress bar (`show_progress`, like `check_sr3_files`).
- (later, 2026-10-21) Investigated the 24 sr3 files reported unreadable by the human's post1 run on DGSA cases 1-400: intact files, transient read errors over Z: (`03_results/2026-10-21_dgsa_sr3_read_errors/`). FACTS/TODO/PROJECT_STATE updated. The official summary files in `DGSA_select_params_dat_files/` were not changed.
- (later, 2026-10-21) `post1_check_out_sr3_files.ipynb`: Step 2 has its own input `sr3_cases_to_check` (None: the cases of Step 1; otherwise only those cases), so some sr3 files can be re-checked without re-running Steps 0-1. Steps 1 and 2 keep the merged tables returned by `save_csv`; Step 4 now rebuilds the summary from the saved `_out_summary.csv` and `_sr3_check.csv` (so it covers every case checked so far, also from earlier sessions) and reports `sr3 not checked` for cases without an sr3 row. Step 3 writes `md5_matches_reference` into the sr3 check csv. `flag_cases` is NaN-safe (rows read back from a csv). Verified on DGSA cases 1-7 in four scenarios (full run; Step 2 alone on 2 cases; new session with Steps 0, 1, 4 only; then Step 2 alone), outputs in a scratch folder.
- (later, 2026-10-21) Headless post1 check for Sherlock (option 2 of the Z:-avoidance suggestions):
  - `build_sim_check_summary(df_out, df_sr3, mismatch_threshold, target_end_date)` and `SUMMARY_COLUMNS` in `post_check_sim_outputs.py` (the Step 4 logic, moved out of the notebook; Step 4 now calls it).
  - `02_code/scripts/post_run_sim_check.py`: CLI that runs Steps 1-4 and writes the same four summary files; `--cases 1-600`, `1,5,9-12` or a csv; `--update` (default) merges into existing files; `--reference-md5` compares instead of writing an md5 list. Defaults are the notebook's Step 0 inputs.
  - `02_code/scripts/sherlock_post1_check.sbatch`: Slurm wrapper, submitted from the results folder on Oak (`sbatch .../sherlock_post1_check.sbatch <prefix> [cases]`), optionally chained to the simulation array with `--dependency=afterany:<jobid>`. Finds the repo root by walking up from the results folder; needs Python with h5py/pandas/numpy/tqdm (`ml python/3.12`, pip --user). Not run on Sherlock yet.
  - Tests: 2 added (summary builder incl. csv round trip and 'sr3 not checked'; case argument parser); all 71 pass. Runner verified from Windows on DGSA cases 1-3, then 4-5 (merged), then case 2 against the written md5 list; notebook scenarios re-run after the Step 4 change.
- (later, 2026-10-21) First Sherlock run of `sherlock_post1_check.sbatch` (job 48830435) failed: `python` is the system Python 2.7 even after `ml python/3.12`, so the runner's f-strings were a SyntaxError. The wrapper now calls `python3` (override with `PYTHON=...`), checks the version (>= 3.8) and the packages before starting, and prints the interpreter. The repo-root walk-up and the results path worked.
- (later, 2026-10-21) `sherlock_post1_check.sbatch` had CRLF line endings (written on Windows); converted to LF, and `.gitattributes` added (`*.sh`, `*.sbatch` -> `eol=lf`) so Linux scripts keep LF on Windows checkouts.
- (later, 2026-10-21) Sherlock check of all 800 DGSA cases succeeded (797 usable). Investigated the 3 failed cases (`03_results/2026-10-21_dgsa_failed_cases/`): all layout S04 in the 3 tightest realizations; 601/783 diverged with calm wells, 687 finished with producers pinned at min BHP (15 % mismatch = production shortfall under the VRI/recycle well control). Diagnostic dat files with extra grid-output dates in `pre_sim_dat_files/DGSA_diagnostic_dat_files/` (not run). FACTS/TODO/PROJECT_STATE updated.
- (later, 2026-10-21) Bug fix `pre_CMG_format_decompress.py`: run-length tokens with an exponent (`2*6.566e-05`) lost the exponent (read as 6.566). Found while checking realization 242 (apparent porosity 6.6; raw GSG max 0.174, sr3 agrees with the fixed reader). New tests `test_pre_CMG_format_decompress.py` (2). Grid files have no such tokens, so the fault/coordinate arrays are unaffected.
- (later, 2026-10-21) DGSA NPV: cases 121 and 566 had no NPV because their energy/water profiles were single 2030-01-01 rows (bad read over Z: of the time axis while the data were fine; the extractor's end-of-run guard did not catch it because the garbled axis also ended in 2030). Re-extracted (31 rows, to 2060) and replaced in `0_DGSA_select_params_energy_water_csv/`; the bad files are kept in `03_results/2026-10-21_dgsa_failed_cases/bad_single_row_profiles/`. `read_sr3` now rejects a time axis that is not strictly increasing (ValueError, retried by `extract_case_checked`); `post2_calculate_npv.ipynb` Step 2 re-extracts an existing profile that does not reach `npv_end_date`. Step 3 of the notebook must be re-run.
- (later, 2026-10-21) Headless delta CFS for Sherlock: `02_code/scripts/post_run_delta_cfs.py` (Steps 1-3 of `post3-5_delta_CFS_from_sr3.ipynb`; same defaults; reuses existing `case<N>_dCFS.csv`; `--cases`, `--overwrite`, `--no-check-summary`) and a generic Slurm wrapper `02_code/scripts/sherlock_run_post.sbatch <script.py> [args]` (submitted from the results folder on Oak; python3, version/package checks, repo root found by walking up). Verified from Windows on DGSA cases 1-3 then 1-4 (tables identical to the notebook's, reuse works). Not yet run on Sherlock.
- (later, 2026-10-21) Sherlock delta CFS run (job 48882512): 797 tables (18 computed there after Z: read errors in the notebook), summary written. `post3-5_delta_CFS_from_sr3.ipynb` Step 3 failed with NameError when Step 2 was not run in the session; Step 3 now loads the `case<N>_dCFS.csv` tables from the dCFS folder if `tables` is undefined (same behaviour as the post1 notebook). Steps 0, 1, 3 without Step 2 reproduce the Sherlock summary exactly.
- (later, 2026-10-21) post3-5_delta_CFS_from_sr3.ipynb: the Step 2 code cell was removed (human request); the Step 2 notes stay and explain how to run it on Sherlock (sherlock_run_post.sbatch post_run_delta_cfs.py --prefix <name_prefix>, options). Step 3 always loads the tables from the dCFS folder and warns about usable cases without a table. Step 0 lost the overwrite / save_cell_values inputs (runner options now). Steps 0, 1, 3 reproduce the Sherlock summary.
- (later, 2026-10-21) DGSA input table:
  - new notebook `02_code/notebooks/post7_assemble_DGSA_params_responses.ipynb` (based on Step 1 of post6): builds the sampled-parameter master of ensemble 261020 if missing, assembles parameters + responses, writes `0_<prefix>_DGSA_params_responses.csv`, checks completeness per layout and parameter correlations.
  - new module `02_code/src/post_dgsa_inputs.py` (`dgsa_table`, `complete_cases`, `parameter_correlations`; default parameters = 9 Petrel + 13 CMG sampled inputs, derived stress columns and file names excluded).
  - `post_representative_sets.py`: `assemble_params_responses(extra_npv_responses=('net_energy_PJ', 'water_m3'))` adds energy/water responses (only where the case has an NPV); `response_columns` accepts text layout ids ('S01'). post6 behaviour unchanged.
  - Built `processed/pre_parameter_sampling/261020_DGSA_select_params_sampled_parameters_master.csv` from the new Petrel export `raw/from_Petrel/261020_realization_sampled_parameters.csv` (human, 2026-10-21; realizations 242-441, 16 with RESULT None, properties from GSG, passed as `allowed_not_complete`) and `DGSA_select_params_sampled_params_seed11.csv` (identical to `DGSA_select_param_sampled_params_seed11.csv`, md5 5a8300e0).
  - Output `DGSA_select_params_dat_files/0_DGSA_select_params_DGSA_params_responses.csv`: 200 parameter sets x 47 columns (22 parameters; NPV at 90 MM$ facility cost, net energy, dCFS per fault and max, for S01-S04; notes). S01-S03 complete; S04 197 (param_id 1, 87, 183 = cases 601, 687, 783). No parameter pair with |Spearman| >= 0.3. Spot-checked against the summaries and the raw Petrel export.
  - Tests: 1 added to `test_post_representative_sets.py`, new `test_post_dgsa_inputs.py` (3); all 77 pass.
- (2026-10-22) post7_assemble_DGSA_params_responses.ipynb Step 4: mean NPV and mean max dCFS by layout, two panels on the shared layout axis (no dual y-axis), P10-P90 whiskers, n per layout; saved as DGSA_select_params_dat_files/0_DGSA_select_params_mean_npv_dCFS_by_layout.png. DGSA batch: mean NPV S01 45, S02 57, S03 37, S04 -21 MM$; mean max dCFS S01 1.11, S02 1.56, S03 0.16, S04 0.27 MPa.
- (2026-10-22) Investigated why PRES_init ranks 4th in the human's DGSA: injection headroom under the absolute 30 MPa BHP cap (03_results/2026-10-22_dgsa_initial_pressure/). FACTS and TODO updated.
- (2026-10-22) Investigated why SH_azi ranks 3rd in the human's DGSA: mostly a chance correlation with P_mean in the 200-set design (03_results/2026-10-22_dgsa_SH_azimuth/). FACTS updated.
- (2026-10-22) Revised the SH_azi DGSA note: PMax shows a similar distribution shift in the low-P_mean sets but low sensitivity, so confounding does not explain all of SH_azi's score; conclusion softened to a mix of direct and inherited effect (README and FACTS updated).
- (2026-10-22) SH_azi vs NPV: no physical path in the model (elastic rock, mean-stress porosity, fixed perm/FTM; initial state identical across azimuths in 30 cases). Note appended to 03_results/2026-10-22_dgsa_SH_azimuth/README.md; FACTS updated.
- (2026-10-22) Change of the fault stress ratio (FST = |tau| / sigma_n', no cohesion), following the delta CFS pattern:
  - `02_code/src/post_delta_fst.py` (`fault_stress_ratio`, `fst_case_row`, `summarize_fst`, `read_existing`), reusing `post_delta_cfs.read_fault_stress` and the per-cell fault planes.
  - `02_code/scripts/post_run_delta_fst.py` for Sherlock (via `sherlock_run_post.sbatch`); writes ONE csv `0_<prefix>_dFST_summary.csv`, one row per case (per fault max dFST, its date/cell, the cell's FST at start and then, max FST; maxima over faults; settings; `fst_note`). Resumes from the csv (same start/end date and layers), rewrites it every 25 cases.
  - `02_code/notebooks/post3-6_delta_FST_from_sr3.ipynb`: Steps 0-1 as dCFS, Step 2 notes (Sherlock), Step 3 load and summarize the csv, Step 4 spread by layout with the 0.6 limit, Step 5 map of one case.
  - Checks: param_clustering cases 1-3 give max FST and max increase identical to `03_results/2026-10-16_fault_stress_ratio/`; DGSA resume test (1-2, then 1-3 and a skipped case); all notebook code cells run on a 3-case test csv (scratch). Tests `test_post_delta_fst.py` (3); all 80 pass.
- (2026-10-22) Slurm wrappers (sherlock_run_post.sbatch, sherlock_post1_check.sbatch) take the results folder from the job working directory ($PWD) instead of SLURM_SUBMIT_DIR, so they can be submitted from anywhere with sbatch --chdir=<results folder>; usage comments and the Step 2 notes of the dCFS and dFST notebooks show the one-command form. The simulation array (submit_parallel_command.sh, cd $SLURM_SUBMIT_DIR) must still be submitted from its folder.
- (2026-10-22) post7 compatible with the dFST data:
  - `assemble_params_responses(fst_summary=...)` (optional) adds `dFST_fault<f>_L<layout>`, `dFST_max_L<layout>`, `FST_fault<f>_L<layout>`, `FST_max_L<layout>`; new response groups 'dFST_faults', 'dFST_max', 'FST_faults', 'FST_max'. Identical notes of NPV/dCFS/FST are written once (`_join_notes`). Without fst_summary the output is unchanged. 1 test added; all 81 pass.
  - `post7_assemble_DGSA_params_responses.ipynb`: input `fst_summary_path` (missing file -> FST groups left out with a message); default responses now include 'dFST_faults' and 'dFST_max'; Step 4 adds a max-dFST panel when present.
  - Sherlock dFST run of the DGSA batch: 797 of 800 cases (601, 687, 783 skipped), max dFST median 0.0098, max 0.188; max FST up to 0.534 (< 0.6).
  - Re-ran post7: `0_DGSA_select_params_DGSA_params_responses.csv` now 200 x 59 (dFST per fault and max for S01-S04 added; spot-checked against the dFST csv). Mean max dFST S01 0.037, S02 0.053, S03 0.0047, S04 0.0071.
- (2026-10-22) Reviewed the well pressure limits (03_results/2026-10-22_bhp_limit_review/); recorded the human decision dFST as the second NSGA-II objective (DECISIONS). FACTS/TODO updated.
- (2026-10-22) Injector limit options from the STARS manual (BHPDEPTH/BHPGRAD, TARGET per well, DWN/DWA/DWB drawdown, WCUTBACK PRS) and practice (Dutch geothermal protocol); per-well limits computed, appended to 03_results/2026-10-22_bhp_limit_review/README.md. TODO updated. No dat files changed.
- (2026-10-22) Proposed per-well limits and a production-driven control for DGSA case 1 (WPRODGROUP + GCONI RECYCLE; TARGET BHP per well), appended to 03_results/2026-10-22_bhp_limit_review/README.md. No dat files changed.
- (2026-10-22) Expected sensitivity/optimization effects of the proposed well settings appended to 03_results/2026-10-22_bhp_limit_review/README.md.
- (2026-10-22) SH_azi physical effect on dFST measured by rotating the initial stress in 5 cases: 0-13 % of max dFST over 158-178 deg (03_results/2026-10-22_dgsa_SH_azimuth/).
- (2026-10-22) Corrected the initial-pressure note and FACTS: the S03/S04 INJ3 headroom applies to every perforated layer (gravity head in the wellbore), not only the top; added the BHP reference/head-method fact.
- (2026-10-22) bhp review: variant with BHPDEPTH/BHPGRAD reproduces the per-well injector limits including the cooling term with one per-case gradient (13.5 - 100 x Temp_grad kPa/m, MAX BHP 5900 at 0 m); checked on case 1.
- (2026-10-22) Tested template v8 BHP settings on case 1 (local STARS, 59 days): injector reference at 0 m aborts (STARS 50 kPa BHP floor); reference 2,500 m with MAX BHP 32101.3 works and applies the limits exactly. Template not edited (raw folder); change recommended to the human. Notes in 03_results/2026-10-22_bhp_limit_review/README.md.
- (2026-10-23) Seed scan for the DGSA design (03_results/2026-10-23_dgsa_seed_scan/): 5,000 LHS seeds with pre3's sampler; seed 2821 gives max |Spearman| 0.043 between any CMG parameter and P_mean (seed 11: 0.175, seed 12: 0.141); seed 968 is the best compromise with Temp_grad (0.056 / 0.130). Verified with latin_hypercube_sampling into a scratch folder; no project files generated.
- (2026-10-23) Verified the regenerated DGSA_select_params2 batch (seed 968, template v8): case list = sampled file, 200 realizations 242-441, 800 dat files match template + case list (repo QC script, scratch copy with params2 inputs), properties exist, wells inside the grid and active, BHP/BHPDEPTH/BHPGRAD lines as intended, no aquifer, max |rho| with P_mean 0.056. DECISIONS/TODO/PROJECT_STATE updated.
- (2026-10-23) Checked the human's v8 template comment and dat_template_log entry (fine; dats still match v8). Wrote DGSA_select_params2_dat_files/submit_parallel_command.sh: one array 1-800 throttled with %200 (CMG license pool), license-failure retry, post1 check chained with --dependency.
- (2026-10-23) Sherlock rejected the params2 submit script (sleep not allowed); removed the license-retry loop from 0_submit_parallel_command.sh, kept the %200 throttle; failed-license cases are to be resubmitted by array list after the post1 check.
- (2026-10-23) Added DGSA_select_params2_dat_files/0_notes.txt: changes from DGSA_select_params (seed 11 -> 968; template v7 -> v8 well limits; submit script), unchanged items, how to run, post-processing notes.
- (2026-10-23) post1_check_out_sr3_files.ipynb: Step 2 code cell removed; Step 2 notes now explain the Sherlock run (sherlock_post1_check.sbatch / post_run_sim_check.py, which writes all four files), options and chaining to the simulation array; Step 3 reads the sr3 check csv (NaN-safe md5). Steps 0, 3, 4 on a copy of the DGSA_select_params Sherlock outputs reproduce its summary and md5 list.
- (2026-10-23) post1 notebook Step 2: added the Step 0 -> sbatch-line option table and the script/wrapper explanation.
- (2026-10-23) params2 check: 758/800 usable; the 39 mismatch cases are all S04 with all wells at both pressure limits in tight realizations (03_results/2026-10-23_params2_mismatch/); a lower rate cap would not help them.
- (2026-10-23) Tested two-way recycling (WPRODGROUP + GCONI RECYCLE added to the existing producer coupling) on case 687 for 1 year: mismatch 112 % -> 0.6 %, smooth rates (03_results/2026-10-23_params2_mismatch/). Spiral check on rate-capped case 1 running.
- (2026-10-23) Spiral check of two-way recycling on case 1 (59 d): matches the one-way run, no oscillation. FACTS/TODO updated; decision (template v9 + rerun) left to the human.
- (2026-10-23) Checked the human's updated template v8 (two-way recycling lines) and the regenerated params2 dat files: 800/800 match template + case list, all carry WPRODGROUP/GCONI. Template log not yet updated for it; previous-run outputs (case*.out/.sr3, summaries) still in the folder. 0_notes.txt updated with the control change.
- (2026-10-24) params2 two-way run: 797/800 usable, max mismatch 3.96 %; 3 unfinished runs (317 S02, 601 S04, 746 S04) diverged on large time steps in tight realizations (03_results/2026-10-24_params2_failed_cases/).

## 2026-10-24 (Claude)
### Code reorganization check (after the human renamed scripts/notebooks and turned delete_* folders into archive/)
- src: 9 modules not used by any active notebook, script, test or other used module moved with `git mv` to `src/archive/261024_<name>.py`: post_CMG2npy, post_combined_analysis_example, post_extract_fgrid_file, post_extract_npy_properties, post_extract_npy_properties_prototype, post_plot_GA_layout_dT, post_plot_fault_properties, pre_sampling (empty), qc_sim_logs. Kept post_fgrid2npy, post_extract_fault_id_and_assemble, pre_CMG_format_decompress: used by post1_extract_grid_coor_fault_id.ipynb, whose imports still used the module names from before the pre_/post_ prefixes (fixed).
- scripts: sherlock_post_delta_CFS.py / _FST.py imported parse_case_arg from the renamed post_run_sim_check (broken); parse_case_arg moved to src/post_check_sim_outputs.py and imported from there by all three Sherlock scripts and the test. Usage comments of the scripts and of sherlock_post_wrapper.sbatch updated to the new names.
- Notebooks updated to the new names: post1 (Step 2 rewritten for the generic wrapper; the post1-specific wrapper is archived, so options are named: --prefix, --cases ...; job log slurm-post_run-<id>.out), post3 dCFS/dFST, post4 x2, pre2 (gsg). 00_project/*.md file names updated; params2 folder 0_notes.txt and 0_submit_parallel_command.sbatch comments updated.
- Checks: all scripts compile; the three Sherlock scripts start (--help); the wrapper passes bash -n; 81 tests pass; no old names left outside archive folders.
- (2026-10-24) Tidy-up: tests/delete_tests was already renamed to tests/archive (human); the 4 undated src/archive files got the 261008_ prefix (archived 2026-10-08, change log of that day); the 21 notebooks of notebooks/archive/261024/ became notebooks/archive/261024_<name>.ipynb and the folder was removed; pre2 (gsg) link to the archived finit notebook updated.
- (2026-10-24) Two-part layout for the post-processing notebooks with a Sherlock option (post1_check_out_sr3_files, post3_delta_CFS_from_sr3, post3_delta_FST_from_sr3); previous versions archived as notebooks/archive/261024_<name>.ipynb.
  - Part A (Sherlock): what the wrapper and the script are, one-time setup, a copy-paste block where only RES and PREFIX change, chaining (post1 after the simulation array; dCFS/dFST after the check), a table of every input with its default, meaning, option and Part B name, examples, how to follow the job (squeue, log slurm-post_run-<id>.out, sacct), and which Part B steps to run afterwards.
  - Part B (notebook): all steps, with the sr3 step restored as code (post1 Step 2 with sr3_cases_to_check and a fallback to the saved .out summary; dCFS Step 2 with overwrite/save_cell_values; dFST Step 2 new, resuming from the csv like the Sherlock script). Step 0 comments updated.
  - Test: every Part B step of the three notebooks ran on 2 cases (outputs in a scratch folder).
