# Check of the extracted properties of realizations 742-841 (2026-11-02)

Question (human): are realizations 742-841 processed correctly? They were extracted from GSG by the human with
`pre2_extract_rels_from_gsg_Vienna.ipynb` on 2026-10-29 (log `261027_realization_property_gsg_extract_log.txt`:
100 extracted, 0 failed; file list `261028_realization_property_filenames.csv`, 300 files). The earlier batches were
moved to subfolders of `processed/pre_properties/`, so its top level holds only 742-841.

## Scripts (read-only on the data)
- `verify_742_841.py` (+ `.log`, `verify_742_841.csv`): copy of `../2026-10-27_real542_641_extraction_check/verify_542_641.py`
  plus the active-cell porosity tail and, where a FINIT exists, FINIT PORO/PERMX against the GSG.
- `field_similarity.py` (+ `.log`): porosity of different realizations compared with each other.
- `batch_design.py` (+ `.log`): what varies across the batch, compared with 642-741.

## Result: the extraction is correct, but the porosity floor was not applied
- **Files correct.** 300 files, no NUL bytes, exactly 792,856 values each. ACTID of 742 and 841 equals 112's.
  Values equal the GSG placed by ACTID with the CMG j reversal: TEMP identical, PORO within 1e-8, PERMX within
  1.6e-6 relative (the `CMG_format_compress` atol merge known from 542-741). Inactive cells 0, active PERMX and TEMP > 0,
  no active PORO = 0.
- **GSG = FINIT** in the 95 realizations with a FINIT (PORO and PERMX within 1e-7 relative, the FINIT's 8 digits).
  750, 752, 764, 799 and 805 have no FINIT (Intersect run failed); their GSG files pass every check, so they are usable
  as decided on 2026-10-17.
- **TEMP** = Temp_grad x depth + 11.00 C exactly; Temp_grad 25.04-34.96 C/km.
- **Porosity floor missing.** The 2026-10-28 decision added step 1b to pre2 (`floor_active_porosity`, `poro_floor = 1e-3`).
  The notebook saved on 2026-10-29 15:57, which ran this batch, no longer contains it, and the log has no floor lines.
  20 realizations have active cells below 1e-3: 2 to 72 cells, lowest value 1.4e-5 (841), none at 0 or below 1e-7.
  That is far milder than the failed params3 realizations (557: 1454 cells, 627: 1136, with zeros), but the files
  differ from what the decided pipeline produces. Fix options: re-extract the 20 PORO files with the floor restored, or
  floor them in place as `02_code/scripts/pre_poro_floor_rerun.py` does. Also restore step 1b in the notebook.

| realization | cells < 1e-3 | lowest |
|---|---|---|
| 841 | 72 | 1.4e-5 |
| 772 | 63 | 1.6e-5 |
| 815 | 53 | 2.1e-5 |
| 802 | 41 | 2.5e-5 |
| 794 | 37 | 3.0e-5 |
| 15 others | 2-31 | 3.6e-5 to 8.5e-4 |

## The batch is one spatial pattern with two varying parameters
- The porosity of all 100 realizations is a monotone transform of one field: Spearman between 742 and 743 is
  0.999999997, Pearson 0.978-0.999 among 742/743/772/800/841. Between realizations of 642-741 Spearman is 0.82.
  Correlation with the V4 trend map is 0.875 in every realization (642-741: 0.83-0.96).
- What varies: mean porosity (implied P_mean 0.065-0.134) and Temp_grad (25.0-35.0 C/km), each with 9-11
  realizations per tenth of its range, as a Latin hypercube gives. Spearman between them is -0.18 (642-741: +0.02).
  The variogram parameters (AC, PV, PMax, AZ) and the random seed are fixed.
- This fits a reduced ensemble with only P_mean and Temp_grad as geological parameters. If that was not intended,
  the Petrel workflow reused one seed and variogram for all realizations.
- No sampled-parameter csv for 742-841 is in `raw/from_Petrel/` yet (261027 covers 542-741), so P_mean and
  Temp_grad could not be compared with sampled values. Before sampling, `merge_petrel_and_sampled_parameters` needs that
  csv, and `post_dgsa_inputs.PETREL_PARAMETERS` must match its columns.

## Floor step restored (2026-11-02, human: "restore the step, I'll re-extract all")
- `pre2_extract_rels_from_gsg_Vienna.ipynb` cell 3: step 1b and `poro_floor = 1e-3` put back exactly as added on 2026-10-28
  (import of `floor_active_porosity`, per-realization log line, floor in the 'Extracting ...' line), markdown note in cell 1
  extended. `skip_existing` set to False, otherwise the re-extraction would skip all 100 existing realizations. The other
  cells are unchanged (asserted); backup of the previous version in the session scratchpad.
- Tested on 841 (PORO only, written to the scratchpad): 72 active cells < 1e-3 set to 1e-3, nothing else changed,
  inactive cells 0, log line `JD_GEOTHERMAL_841: 72 active cells with porosity < 0.001 set to 0.001`. `test_pre_floor_porosity.py` 4 pass.
- After the re-extraction, check with `python verify_742_841.py 742 841 1e-3` (third argument = floor: the expected PORO
  is the floored GSG porosity). Expected: no errors, PORO_maxabs about 1e-8, 'written PORO below the floor: 0 cells', and
  the floored cells per realization equal to the table above (20 realizations; the log of the run lists the same counts).
  Tested on 840-841 against the current unfloored files: 841 flagged (72 cells, max difference 9.9e-4), 840 passes.

## Re-extraction with the floor (human, 2026-11-02 08:40-11:49): checked, no problems
- Log: run with 'porosity floor 0.001', 100 extracted, 0 failed; 20 floor lines (454 cells), the same realizations and
  counts as the table above. All 300 files rewritten.
- `python verify_742_841.py 742 841 1e-3` (`verify_742_841_floor.log`, `verify_742_841_floor0.001.csv`): 0 errors; PORO
  equal to the floored GSG porosity within 1e-8, PERMX within 1.6e-6 relative, TEMP identical; inactive cells 0; no
  active PORO below 1e-3 in any file; GSG = FINIT in the 95 with a FINIT; ACTID of 742/841 = 112's.
- Per realization the floored cells (log) = the GSG cells below 1e-3 = the cells below 1e-3 in the first extraction.
  841, 772: exactly those cells are 0.001, every other active cell equals the GSG. Mean active porosity changes by at
  most 1e-7 (841); PERMX and TEMP are unchanged.
