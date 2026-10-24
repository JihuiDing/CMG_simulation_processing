# 2026-10-12 check of `post2_extract_sim_results_Vienna_robust.ipynb`

Data: `01_data/geothermal_Vienna/processed/pre_sim_dat_files/example_sim_results/` (20 cases, Sep 28 GA runs, realizations 112-121; copied from `Z:/jding/project_OMV_geothermal/well_placement_optimization_GA/ga_simulations/sim_gen_000`, byte-identical to the originals).

Method: ran the notebook's Option B (`extract_case_local`, Report.exe 2024.20, local temp dir, float32) on all 20 cases with the notebook's 5 properties, writing npy files to the scratchpad. `02_code/scripts/qc_run_post2_extraction.py` reproduces it (args: output folder, comma-separated case numbers). Log: `report_exe_extraction_log.txt`. sr3 integrity: `02_code/scripts/qc_scan_sr3_integrity.py` -> `scan_example_sr3.csv`.

## Results

Extraction (Report.exe path): 18 of 20 cases ran without error (about 42 s per case). Each has 4 output times (2030/40/50/60), 401,735 nonzero cells and no NaN.

Damaged sr3 files: case2, case14 and case16 contain two 1 MiB-aligned all-NUL blocks each, the same damage pattern as the FINIT copies (FACTS.md). The originals in `sim_gen_000` are damaged identically, so the damage happened before the copy into the repo.
- case2, case16: Report.exe writes an rwo with no data. `CMG_rwo2npy` raises "no TIME or K,J headers found", so the case is reported as failed. Correct behaviour.
- **case14: silent failure.** The NUL blocks hit PRES and TEMP at the 2050 output. Report.exe writes zeros for that time step, and the notebook reports the case as OK. Its only data check (`expected_active`) looks at t0. case14_PRES.npy and case14_TEMP.npy contain all zeros at t = 2050.

## Problems in the notebook

1. Import error: the notebook does not add `02_code/src` to `sys.path`, so `from post_CMG2npy_robust import ...` fails when run from `02_code/notebooks/` (ModuleNotFoundError, confirmed).
2. Step 0 inputs are from the August runs: `name_prefix='260812'`, `n_cases=80`, `sim_results_folder_path = ./260812_sherlock` (does not exist relative to the notebook). The new param_clustering runs have 192 cases.
3. `expected_active` is checked only at the first time step. A zeroed later time step passes (case14). The check should cover every time step.
4. `expected_active = 401735` held for all 18 readable cases, including realization 117 with 2 zero-porosity cells. It is a grid property here, but it is hard-coded.
5. Step 3 checks the shape of `property_list[0]` only. A case with some properties missing is not listed.
6. The local copy of the sr3 is checked by size only. NUL-block damage keeps the size.

## sr3 is HDF5: direct extraction with h5py

`SpatialProperties/<time index>/<PROP>` holds float32 values for the 401,735 active cells. `SpatialProperties/000000/GRID/IPSTCS` gives their 1-based natural cell index (i fastest, then j, then k; CMG order), and `General/MasterTimeTable` gives day and date for each time index. Case1 rebuilt this way matches the Report.exe arrays: zero pattern identical, max relative difference 5e-6 for STRESMXP/STRESMNP/STRESINT/PRES. TEMP is stored in K and needs -273.15 to match °C (max difference 5e-4 °C). Units come from `General/UnitsTable`. Five properties took 0.9 s, against about 42 s with Report.exe. A damaged dataset raises an error in h5py, where Report.exe silently writes zeros.

## All 200 sr3 in `sim_gen_000` (2026-10-12)

`scan_sim_gen_000_sr3.csv`, `scan_sim_gen_000_damaged_local_read.csv`
- 29 of 200 (14.5 %) contain 1 MiB-aligned NUL blocks: cases 2, 14, 16, 24, 31, 33, 46, 48, 49, 58, 81, 84, 93, 95, 104, 107, 119, 131, 136, 137, 144, 146, 147, 161, 174, 182, 186, 196, 199. The originals are already damaged; the copy into the repo is faithful.
- To separate real damage from read errors, each damaged file was copied to local disk (md5 equal to the source, read twice) and every dataset was read there. Every damaged file has at least one unreadable dataset. 14 have damage in the 5 extracted grid properties. Only case95 and case131 have damaged well data (`TimeSeries/WELLS` or `SPECIAL HISTORY`), and these two already have NaN NPV in `0_npv_summary.csv`. The other 27 have intact well data, so the GA NPV values are not affected.
- Grid and well datasets are gzip-chunked. A damaged chunk therefore raises an error in h5py rather than reading as zeros. Report.exe hides the same error (case14: zeros).
- Reads over `Z:` can also fail transiently. In one pass, intact datasets of case3 and case4 raised errors that did not repeat. A read error over the share is not proof of damage, so check a local, md5-verified copy.
- `TimeSeries/GROUPS/Data` contains NaN in intact files as well (normal).
- The originals on Sherlock may still be intact. Re-copy the 29 files and verify their md5 (e.g. `rsync -avc`, as for the FINIT files).
