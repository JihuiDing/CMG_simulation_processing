# experiment log

## 2026-10-09 FINIT extraction failures (Claude)
- Question: are the 25 skipped FINIT extractions a parser problem?
- Method: read-only scan of FINIT/F0000 files in the original source, the Sep extraction copies and the repo raw copies (NUL runs, md5, declared vs parsed array sizes). Script: `02_code/scripts/qc_scan_finit_integrity.py`
- Result: not a parser bug. Copies made over `Z:` contain 1 MiB NUL blocks. All 25 skipped realizations are clean at the source. 53/96 repo raw copies are corrupted.
- Output: `03_results/2026-10-09_finit_integrity/`

## 2026-10-09 property verification (Claude)
- All 288 property files (96 realizations) checked against the clean raw FINIT/F0000 with independent code (`02_code/scripts/qc_verify_extracted_properties.py`).
- Result: all correct. Differences of at most 1e-8 come from the `np.isclose` default `atol` in `CMG_format_compress`.
- Finding: TEMP (and the whole F0000) is identical across all realizations, although `Temp_grad` was sampled in Petrel.
- Output: `03_results/2026-10-09_property_verification/`

## 2026-10-12 sampled-parameter master check (Claude)
- Question: are the parameters in `processed/pre_parameter_sampling/260904_sampled_parameters_master.csv` properly sampled?
- Method: compare with the Petrel ensemble csv and with `master_sampled_params_seed11.csv`, re-run `latin_hypercube_sampling` (seed 11, notebook bounds), and check bounds, strata, correlations and the derived stress columns. Script: `02_code/scripts/qc_verify_sampled_parameters.py`
- Result: sampling is correct (Petrel: LHS of 100 with 4 failures removed; CMG: LHS of 96, reproducible, independent of the Petrel parameters). However, HCAP_res, THEXPCOEF and E_kPa in the master file are rounded to 3 significant digits (errors up to 0.45 %; E_kPa has only 51 distinct values), most likely from saving in Excel.
- Output: `03_results/2026-10-12_parameter_sampling_check/`

## 2026-10-12 param_clustering dat file check (Claude)
- Question: are the 192 dat files in `processed/pre_sim_dat_files/param_clustering_dat_files/` set up correctly?
- Method: rebuild the case list from layouts × seed-11 parameters, match each dat file against the template with the placeholders as capture groups, check property files, well cells (active in all 96 realizations, fault cells, spacing) and the reference block depth. Script: `02_code/scripts/qc_verify_dat_files.py`
- Result: all 192 files correct. Open: the 2040/2050 output dates are commented out in the GA template (grid output only at 2030 and 2060), and the include paths now point to `../data_gridfiles` and `../data_properties`.
- Output: `03_results/2026-10-12_dat_file_check/`

## 2026-10-12 include files for the param_clustering runs (Claude)
- Question: are the copied `data_gridfiles/` and `data_properties/` next to the dat folder good?
- Method: byte comparison with `pre_properties`; NUL scan and md5 against all earlier copies of the grid files; content checks (corner centres vs coordinate npy, null vs PORO, pinch-out, fault faces vs fault ids, well cells). Script: `02_code/scripts/qc_verify_sim_include_files.py`
- Result: all copies good. Notes: 3 active cells with PORO = 0 in realizations 117 and 151, far from the wells; 4 active cells flagged as pinched out.
- Output: `03_results/2026-10-12_dat_file_check/`

## 2026-10-12 post2 robust notebook on example results; sr3 integrity (Claude)
- Question: can `post2_extract_sim_results_Vienna_robust.ipynb` fail on real results? Can sr3 be read without CMG?
- Method: ran Option B (`extract_case_local`, Report.exe) on the 20 example cases; scanned all 200 sr3 in `sim_gen_000` for NUL blocks and read every dataset (local md5-verified copies for damaged files); rebuilt case1 grid arrays with h5py and compared them with Report.exe. Scripts: `02_code/scripts/qc_run_post2_extraction.py`, `02_code/scripts/qc_scan_sr3_integrity.py`
- Result: 29/200 sr3 damaged (NUL blocks). Report.exe failed on 2 example cases and silently wrote zeros for one time step on case14; the notebook passed case14. Notebook also has an import error and outdated Step 0 inputs. h5py reproduces Report.exe (5e-6 relative; TEMP in K) about 45x faster and raises on damaged chunks. GA NPV is unaffected: only cases 95 and 131 have damaged well data, and both are already NaN.
- Output: `03_results/2026-10-12_post2_robust_check/`

## 2026-10-13 refactored post1 check on example and sim_gen_000 (Claude)
- Question: does the refactored notebook reproduce the old .out results, and does the new sr3 check find the known damage?
- Result: .out summary identical to `0_out_summary.csv` (200 cases); sr3 check finds the same 29 damaged files as the 2026-10-12 scan; reference-md5 comparison detects an altered entry. 170 of 200 sim_gen_000 cases usable.
- Output: `03_results/2026-10-13_post1_check_sim_outputs/`

## 2026-10-13 failed param_clustering cases 79 and 175 (Claude)
- Question: why did cases 79 and 175 not finish?
- Method: Slurm logs, .out, local rerun log, sr3 (initial grid, well time series), realization 193 properties vs the ensemble
- Result: same parameter set (79, realization 193) in both layouts. Late time-step collapse (case 79, also in the human's local rerun) and convergence failure (case 175). Wells are calm (all injectors at the BHP limit, no control changes). Realization 193 has many near-zero-porosity cells, but so do realizations that ran fine. Cause not located; diagnostic rerun with grid output recommended.
- Output: `03_results/2026-10-13_failed_cases_79_175/`

## 2026-10-13 NPV notebook review (Claude)
- Question: is `post2_calculate_npv.ipynb` / `calculate_npv.py` a correct implementation of the economic model in `raw/economic_model/`?
- Method: parameters, equation and well geometry checked against the spreadsheet and screenshots; independent recomputation of 4 sim_gen_000 cases
- Result: arithmetic reproduces exactly. Open model question: the layout-dependent flowline CAPEX (23.5-44.1 MM$) charges the horizontal offset twice and contradicts "CAPEX_facilities is constant". Notebook paths/grid/sys.path not set up for this repo.
- Output: `03_results/2026-10-13_npv_review/`

## 2026-10-13 case 79 diagnostic rerun (Claude)
- Question: where does the case 79 instability start?
- Method: log/.out of the human's rerun with grid output at 2049-2051; sr3 pressure, temperature and stress fields vs good cases and vs other tight realizations
- Result: fatal "block attached to an aquifer too close to steam conditions" at (1,104,9), 2051-02-16. Before it, pressure builds up to 48.6 MPa in the tight north tip next to the aquifer-attached columns (50/51,248), from added fluid (total stress +1.3 MPa only). The boundary aquifer is the likely driver; near-zero-porosity cells are not involved. Test without the aquifer / with Fetkovich recommended.
- Output: `03_results/2026-10-13_failed_cases_79_175/`

## 2026-10-14 case 79 aquifer tests (Claude)
- Runs by the human: no aquifer (finished 2060), Fetkovich aquifer (failed 2041-01-20, same signature as case 175), semi-analytical (failed 2051-02-16)
- Result: the boundary aquifer causes the failures; without it the north tip does not build up. The Fetkovich failure block is not identified (failing step not saved).
- Output: `03_results/2026-10-13_failed_cases_79_175/`

## 2026-10-14 NPV with the Vienna economic assumptions (Claude)
- Question: NPV of the param_clustering cases with no inter-facility flowline, water handling on produced water, heat price without conversion (human decision)
- Method: notebook `post2_calculate_npv.ipynb` executed end to end (save folder redirected to scratch); the same profiles also evaluated with `inter_facility_flowline=True`
- Result: 190 NPVs, min -258.6, median 16.2, max 207.5 MM$, 105 positive (before: -289.9 / -15.0 / 176.7, 90 positive). The change per case is exactly the old flowline CAPEX (31.61 MM$ layout 1, 30.80 MM$ layout 2); ranks change by at most 2. Water and energy terms unchanged (already produced water / net heat).
- Output: `03_results/2026-10-14_npv_vienna_assumptions/`

## 2026-10-14 delta CFS on the faults (Claude)
- Question: maximum delta CFS per fault per param_clustering simulation, from the sr3, as the second GA objective
- Method: `post3-5_delta_CFS_from_sr3.ipynb` executed end to end (save folder redirected to scratch); frame and conventions checked with `qc_verify_delta_cfs.py`
- Result: direction vectors are in (east, north, up) (t0 azimuths; cooling tilt signs above/below the reservoir; z sign changes the maxima by -60 to +200 %, so it matters). t0 resolved stresses equal the existing per-cell FSA to 0.05 kPa. 192 cases: fault 0 max 0.03-0.35 MPa, fault 1 max 0.13-2.87 MPa (median 0.72); fault 1 always larger. Max delta CFS correlates with NPV (Spearman 0.86). The maximum is often in the over-/underburden fault cells (layers 2-3, 22-23). Cases 79 and 175 are now runs without the boundary aquifer.
- Output: `03_results/2026-10-14_delta_cfs/`

## 2026-10-14 representative parameter sets for the optimization (Claude)
- Question: 20 representative parameter sets (of 96) from clustering on NPV and max delta CFS (faults 0, 1), for layout 1, layout 2 and both
- Method: `post6_select_representative_sets.ipynb` (k-means on z-scores, representative = member closest to the centre, weight = cluster size / 96), executed with the save folder redirected to scratch; statistics against the ensemble and random subsets
- Result: weighted representatives reproduce the clustered responses' statistics to 0.03-0.06 std (random 20: 0.13 median); unweighted they are no better than random. Only "both" keeps the L2 - L1 differences of all responses (|error| <= 0.06 std). Tails (P90) less well (up to 0.26 std). Sets not unique (near-equal k-means minima); features rounded for reproducibility.
- Output: `03_results/2026-10-14_representative_sets/`

## 2026-10-16 fault stress ratio for the NSGA-II constraint (Claude)
- Question: how close are the param_clustering runs to the planned constraint (stress ratio <= 0.6), and does the constraint change the representative-subset selection?
- Result: max ratio 0.34-0.47 in all 192 cases (margin 0.13); set by the initial stresses (corr 0.95 2030 vs 2060; Sh, Sv gradients), little by the layout (|L2-L1| <= 0.038). The highest-ratio sets are known in advance (86, 12, 82, 81, 11, 55); suggestion: evaluate the constraint on the representatives plus those sets. Maximum often in the top layer.
- Output: `03_results/2026-10-16_fault_stress_ratio/`
