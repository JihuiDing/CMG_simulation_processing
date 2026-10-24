# FINIT / F0000 integrity check (2026-10-09, Claude)

## Question
Why were 25 of the 96 completed realizations skipped by the FINIT property extraction
(`01_data/geothermal_Vienna/processed/pre_property_file_names/260904_realization_property_extract_log.txt`)?
Is it a parser problem?

## Answer
It is **not a parser problem**. The files that were parsed contained **1 MiB blocks of NUL bytes**
at MiB-aligned offsets. These blocks replace the real ASCII text, and the size stays the same.
The parser stops at the first non-numeric token, so a NUL block inside PORO, PERMX, ACTID or TEMP
truncates that array. The mismatch check in `generate_full_properties` then correctly skips the realization.

The zeroed blocks are introduced when files are **copied over the `Z:` (Oak SMB) mount**. Each copy is damaged in different places:

| realization | original source (`preCMGsim/data/.../Petrel_realizations`) | Sep copy parsed (`preCMGsim/results/.../finit_files`) | repo copy (`01_data/.../raw/pre_Petrel_realizations`) |
|---|---|---|---|
| 112 (good) | clean | clean, same md5 | clean, same md5 |
| 125 | clean | 5 MiB NUL (24, 39, 42, 81, 112 MiB) | clean, same md5 as source |
| 148 | clean | 4 MiB NUL (11, 19, 29, 154 MiB) | 1 MiB NUL (36 MiB) |
| 209 | clean | 3 MiB NUL (27, 30, 59 MiB) | 2 MiB NUL (32, 110 MiB) |
| 210 | clean | 2 MiB NUL (32, 44 MiB) | 2 MiB NUL (16, 29 MiB) |

The truncated counts in the Sep log match the MiB boundaries. For example, 151339 values (148, 161) is the 16 MiB position in this file layout, and 331095 (176, 181) is the 32 MiB position.

## Full scans (all 100 realizations)
Produced by `02_code/scripts/qc_scan_finit_integrity.py`. It is read-only and uses the same number regex as the production parser.

- `scan_old_source_preCMGsim_Petrel_realizations.csv`: original source
  - All 25 skipped realizations are clean (FINIT and F0000), so **all 25 are recoverable**.
  - The FINIT files of 115, 116, 117 and 118, and the F0000 of 117, contain NUL blocks, but outside PORO/PERMX/ACTID/TEMP.
- `scan_repo_raw_pre_Petrel_realizations.csv`: repo raw copy (made 2026-10-08)
  - 53 of 96 realizations have NUL blocks in FINIT and/or F0000.
  - 18 have damaged PORO/PERMX/ACTID/TEMP: 131, 135, 137, 140, 148, 151, 152, 157, 162, 164, 170, 171, 193, 202, 205, 206, 209, 210.
  - Re-reading gave identical md5s, so the damage is on disk and not caused by transient read errors.
- 122, 132, 186 and 207 have no FINIT/F0000 at all. These are the Petrel failures (`None` in `260904_realization_sampled_parameters.csv`).
- Where a file is clean in both locations (133 files), the md5s are identical.

## After recopying on Sherlock (2026-10-09)
The human deleted `raw/pre_Petrel_realizations/` and recopied it on Sherlock (`rsync -avc`, Oak to Oak, no Windows client involved), from the Petrel sim folder.
`scan_repo_raw_after_sherlock_recopy.csv` shows:
- All 96 realizations with files are clean: no NUL bytes, and PORO/PERMX/ACTID/TEMP are complete in every FINIT and F0000.
- 187 of 192 files are md5-identical to the `preCMGsim` copy. The 5 that differ are the `preCMGsim` files with NUL blocks (FINIT of 115-118, F0000 of 117); the new copies of these are clean.
- So the repo raw folder is now a clean copy, and is cleaner than the `preCMGsim` copy.

## Other checks
- All 213 files in `processed/pre_properties/` contain no NUL bytes.
- The 71 realizations that were extracted are safe for PORO, PERMX and TEMP. A NUL block in any extracted array always truncates it and triggers the mismatch error, so it cannot pass silently.
- All files in `raw/from_Petrel/` (including the 450 MB `.fgrid`) contain no NUL bytes.

## Caveat
"Clean" means "no NUL bytes and the declared array sizes match." There is no Petrel-side checksum,
so other kinds of corruption cannot be ruled out. The NUL-block pattern is the only one observed.
