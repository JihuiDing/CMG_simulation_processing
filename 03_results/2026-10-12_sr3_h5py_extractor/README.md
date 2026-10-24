# 2026-10-12 h5py sr3 extractor (`post_sr3_to_npy`)

New code:
- `02_code/src/post_sr3_to_npy.py`: `sr3_to_npy` (read grid properties from one sr3), `extract_case_sr3` (one case to `caseN_PROP.npy` + `caseN_times.csv`), `copy_verified` (md5-checked local copy), `get_unit_conversion`, `get_grid_times`
- `02_code/notebooks/post2_extract_sim_results_Vienna_h5py.ipynb`: same steps and output format as `post2_extract_sim_results_Vienna_robust.ipynb`, without CMG software
- `02_code/tests/test_post_sr3_to_npy.py`: 10 tests on synthetic sr3-like files (cell mapping, unit conversion from the sr3 tables, static property, float16/other dtypes rejected, npz lossless and replacing npy, loader refusing two versions, missing property, wrong shape/active count, NUL-damaged chunk raises and writes nothing, npy/times output). All 25 tests pass.
- `02_code/scripts/qc_verify_sr3_extractor.py`: comparison with the Report.exe extraction

## Validation

Data: the 20 example cases (`processed/pre_sim_dat_files/example_sim_results`). Reference: Report.exe 2024.20 via `extract_case_local` (post_CMG2npy_robust), run on the same files (`../2026-10-12_post2_robust_check/`).
Output: `compare_h5py_vs_report_exe.csv`, `h5py_validation.log`

- 17 cases compared (5 properties each): identical shape (139, 248, 23, 4) and identical zero pattern. Max absolute difference 0.051 kPa for the stresses and PRES (relative max 5e-6) and 5e-4 C for TEMP, which is the rounding in the rwo text. The h5py values are the stored float32.
- Damaged sr3 (case2, case14, case16): all three raise after 3 attempts, and no npy is written. Report.exe failed on case2 and case16, and silently wrote zeros at 2050 for case14 PRES/TEMP.
- Speed: about 2 s per case including an md5-verified local copy of the 94 MB sr3, against about 42 s with Report.exe.
- Notebook executed end to end (save folder redirected to a scratch folder): 17 cases extracted in 54 s, the 3 damaged cases listed as failed and missing.

## Cases with different numbers of time steps

Checked on `sim_gen_000` case125-127. case126 terminated early at 2050 (`0_out_summary.csv`), so its sr3 has 3 grid outputs. The h5py extractor takes the times from each case's own sr3: case126 gives (139, 248, 23, 3) and case125/127 give 4 time steps (PERMI 1 each). case126 matches Report.exe (same shape and zero pattern, max relative difference 5e-6). Notebook Step 2 lists such cases under "different number of time steps". The time index in `caseN_times.csv` is the simulator step number and differs between cases (2040 is index 32, 46 and 33 in case125-127), so match times across cases by `days` or `date`, not by index.

## Storage precision and file format

Measured on case1, 3 and 13 (h5py float32 arrays):

| property | max value | float16 step at max | float16 max error | float16 error in t_end - t0 (p99) |
|---|---|---|---|---|
| STRESMXP | 57065 kPa | 32 kPa | 16 kPa | 28 kPa |
| STRESMNP | 25259 kPa | 16 kPa | 8 kPa | 13 kPa |
| STRESINT | 38037 kPa | 32 kPa | 16 kPa | 21 kPa |
| PRES | 42984 kPa | 32 kPa | 16 kPa | 24 kPa |
| TEMP | 139 C | 0.125 C | 0.06 C | 0.08 C |

float16 errors are comparable to the stress changes of interest for fault slip (often 10-100 kPa), and its maximum (65504) is close to STRESMXP, so larger stresses would overflow to inf. Decision: float16 is rejected (`check_dtype`), and float32 (lossless against the sr3) stays the default. float64 is allowed but adds nothing.

To reduce size without loss, `file_format='npz'` writes `np.savez_compressed` files (array under key `data`). In the notebook test it gave arrays identical to the npy for case1 and case3 (5 properties), and case1 shrank from 63.4 MB to 26.5 MB (2.4x). npz cannot be memory-mapped. `load_extracted(folder, case, property)` reads either format, and refuses a folder holding both for the same case and property. Writing one format removes the other for that case and property. The notebook checks dtype and file format once before the loop (a float16 setting stops at Step 1).

## Notes and limits

- The sr3 layout is not documented by CMG. It was checked for STARS 2025.20 (sr3 version 1.0.8). After a CMG upgrade, re-run `qc_verify_sr3_extractor.py` on a few cases.
- Units come from the sr3 tables (internal -> output unit of the run, e.g. TEMP K -> C), as Report.exe does. Only single-dimension or dimensionless properties are supported; compound units raise `NotImplementedError`.
- Static properties (`STATIC_PROPERTIES` = PERMI, PERMJ, PERMK, POROS, MODBVOL) are written at the first grid-output time only and are extracted with a single time step, shape (139, 248, 23, 1), as Report.exe does. Checked on case1: PERMI, PERMK and POROS match Report.exe (same zero pattern, max relative difference 5e-6; PERMI/K converted from m2 to md by the sr3 unit table). Every other property must be present at every grid-output time, or it raises. The static set is explicit, not inferred: with only two output times (the param_clustering runs), a dynamic property lost at the last time would otherwise look static. Add other static keywords with the `static_properties` argument.
- `caseN_times.csv` is new (time index, days, date). Report.exe output had no times file.
