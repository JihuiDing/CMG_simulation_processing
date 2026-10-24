# DGSA_select_params: 24 "unreadable" sr3 files are transient read errors over Z:, not damaged files

Date: 2026-10-21. Code: `post_check_sim_outputs.py` (2026-10-21), `investigate_bad_sr3.py` (this folder).

## Question
The human ran `post1_check_out_sr3_files.ipynb` on cases 1-400 of `DGSA_select_params_dat_files` (08:59-09:13 on 2026-10-21).
24 sr3 files were reported unreadable (`0_DGSA_select_params_sim_check_summary.csv`): 19 x "bad symbol table node signature",
2 x "unable to determine object type", 3 x "wrong B-tree signature". No file had NUL blocks. What is the cause?

## Findings (facts)
- All 24 .out files finished normally and reached 2060-01-01. sr3 and .out mtimes equal the end-of-run time in the .out (the simulations write directly to Oak; there is no copy step).
- All 400 cases had finished (last 08:36) before the check started (08:59), so no file was being written during the check.
- The 24 cases are spread over each Slurm job's finish order (ranks from the last finisher 2-99), not clustered at the end (`finish_order_analysis.txt`).
- Re-read over Z: about 1-2 h later (`bad_sr3_scan.csv`): no zero-filled 64 KiB block in 23 files (one 64 KiB zero block at the very end of case389, normal HDF5 padding); every HDF5 object of every file readable (100 objects per file, as in good files); md5 identical to the md5 recorded in the human's check. So the bytes did not change between the failed read and the successful one.
- A local copy (md5-verified) of 3 files reads fine.
- `check_sr3_files` with the notebook settings (n_retries = 2) on the 24 cases over Z: (`bad_sr3_recheck.csv`): all ok, 2 grid-output times, last grid date 2060-01-01, md5 unchanged.

## Interpretation
The sr3 files are intact. The errors were transient read failures over the Z: (Oak SMB) mount, which persisted through the 3 attempts (1 s apart, about 2 s in total) but cleared within 1-2 hours. The same effect was noted before (`00_project/FACTS.md`); here the rate was 24 of 400 (6 %). The HDF5 error types (bad signatures in a group's B-tree node / object header) are what a wrong or stale page returned by the file system produces. Why the retries did not help is not known; a longer wait between retries, or a local copy before reading, may be needed.

## Recommendation
- Re-run Step 2 (and 3, 4) of the notebook for these 24 cases (`cases_to_check = [109, 110, 111, 129, 150, 205, 215, 230, 241, 274, 277, 280, 283, 302, 304, 315, 334, 337, 350, 354, 355, 389, 395, 400]`, `update_existing_csv = True`), which replaces their rows in the summary files; or set `copy_local_first = True` for the whole batch.
- Downstream extractions should also retry / copy locally when a read fails, and never treat a transient error as a result.
