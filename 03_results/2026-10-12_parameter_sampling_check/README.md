# 2026-10-12 check of `260904_sampled_parameters_master.csv`

Checked file: `01_data/geothermal_Vienna/processed/pre_parameter_sampling/260904_sampled_parameters_master.csv` (96 rows, 37 columns). It is the Petrel ensemble parameters (`raw/from_Petrel/260904_realization_sampled_parameters.csv`) joined to the LHS output `master_sampled_params_seed11.csv` (cell 4 of `pre3_generate_sim_files_Vienna_GA.ipynb`, seed 11).

Script: `02_code/scripts/qc_verify_sampled_parameters.py` (read-only, needs scipy). Run with Anaconda Python 3.12:
`python 02_code/scripts/qc_verify_sampled_parameters.py 03_results/2026-10-12_parameter_sampling_check`
Output: `verify_sampled_parameters_master.csv` (one row per sampled column).

## Results

Correct:
- Rows: the 96 rows are the 96 Complete Petrel realizations. 122, 132, 186 and 207 failed and are excluded. There are no duplicates, and in every row the PORO/PERMX/TEMP file numbers match the realization name.
- Petrel columns: equal the Petrel csv to ≤ 5e-8 relative (8–9 significant digits). `LOOP` (counter 1–100) was dropped.
- Petrel sampling: each of the 9 parameters fills all 100 strata of its range, so it is a Latin hypercube of 100. The inferred ranges are Temp_grad [0.025, 0.035], P_std [0.01, 0.02], P_mean [0.065, 0.135], AC [0.2, 0.5], Zmin [0.045, 0.085], Zmax [0.085, 0.195], PV [10, 100], PMax [1000, 5000] and AZ [0, 359]. The 4 failures sit at mixed percentiles across the parameters, with no pattern. Removing them leaves 96 samples that are still close to stratified.
- CMG (LHS) sampling: `master_sampled_params_seed11.csv` is reproduced exactly by re-running `latin_hypercube_sampling` with the notebook inputs. All 13 parameters are within the notebook bounds, with one sample in each of the 96 strata. Pairwise correlations: 2 of 78 CMG-CMG pairs and 5 of 117 Petrel-CMG pairs have |r| > 0.20, which is about the 4 and 6 expected by chance (max |r| 0.28). The CMG parameters are independent of the Petrel parameters.
- Derived stress columns match a recomputation from the master values to within 1.7e-4 relative, which comes from the 6-digit storage. |Sv| > |SH| > |Sh| holds in every row.

Problem:
- Three columns in the master file are rounded to 3 significant digits (`2.79E+06` instead of `2.79393e+06`), most likely from saving the file in Excel. The other columns, and the derived stress columns computed from the unrounded values, are unaffected.

| column | max rel. error | distinct values | LHS strata filled (of 96) |
|---|---|---|---|
| HCAP_res_J/m3-C | 0.20 % | 76 | 76 |
| THEXPCOEF_1/C | 0.45 % | 87 | 84 |
| E_kPa | 0.16 % | 51 | 51 |

The errors are small in value. However, dat files built from the master would not match the seed-11 file, and the LHS stratification of these three parameters is lost: for example, E_kPa has only 51 distinct values.

## Not checked

- Whether the parameter ranges are physically appropriate (bounds taken as given in the notebook).
- Which file the dat generation will read. Step 3 of the GA notebook currently reads `results/gen_000_sampled_params_seed11.csv`, not the master.

## Fix (2026-10-12)

The master was rebuilt with `merge_petrel_and_sampled_parameters` (`02_code/src/pre_parameter_sampling.py`). The Excel-saved version was kept as `processed/pre_parameter_sampling/delete_files/261012_excel_260904_sampled_parameters_master.csv`. Re-running the QC script on the rebuilt file: all 13 LHS columns equal the seed-11 file exactly and fill 96/96 strata, and the Petrel columns equal the Petrel csv exactly. `verify_sampled_parameters_master.csv` in this folder is from the rebuilt file. The table above describes the old file.
