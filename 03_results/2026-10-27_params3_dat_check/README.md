# Check of the DGSA_select_params3 dat folder (2026-10-27)

Question (human): are the dat files and the other files in `processed/pre_sim_dat_files/DGSA_select_params3_dat_files/` set correctly?

Batch: `pre3_generate_sim_files_Vienna.ipynb`, seed 3369 (`03_results/2026-10-27_params3_seed_scan/`), ensemble 261027 (realizations 542-741, V4 trend), template `JD_geothermal_base_model_v8.dat`, layouts S01-S04 (`DGSA_select_params_to_simulate.csv`); 4 x 200 = 800 cases. Folder: case list, `0_submit_parallel_command.sbatch`, case1-800.dat.

QC: the repo scripts `02_code/scripts/qc_verify_dat_files.py` and `qc_verify_sim_include_files.py`, copied here with the params3 inputs (`qc_dat_params3.py`, `qc_inc_params3.py`; only the input lines changed). Logs `qc_dat_params3.log`, `qc_inc_params3.log`; tables `verify_dat_files.csv`, `verify_well_locations.csv`, `verify_gridfiles_md5.csv`. Both: no problems found.

## Results
- Sampled parameters (`DGSA_select_params3_sampled_params_seed3369.csv`): equal to `qmc.LatinHypercube(d=13, seed=3369)` scaled to the notebook bounds (max relative difference 5e-6, the csv's 6 significant digits, as in params2); all within bounds; rows paired with 542-741 in order, PORO/PERMX/TEMP of one realization; derived stress columns recomputed (beta, cos/sin 2beta, sigma_x/y_grad, reference stresses at the block centre 2,374.671 m) agree. Columns identical to the params2 file.
- Case list: cross join of the 4 layouts and the 200 sets, cases 1-800 (S01 1-200, S02 201-400, S03 401-600, S04 601-800).
- Dat files: all 800 equal the v8 template outside the placeholders, every placeholder value equals the case list (212 occurrences, 32 distinct), no placeholder, NUL or nan left. case1 differs from params2 case1 only in the values and one comment line ("injectors also follow the producers") added to v8 after params2 was generated.
- Include files: `data_properties/` has the 600 files of 542-741, byte-identical to `processed/pre_properties/`; grid files without NUL bytes and with the same md5 as all other copies (22-28 each); corners match the coordinate npy; null/pinch-out arrays consistent; fault transmissibility faces on the fault cells.
- Wells: inside the grid, 16 perforated layers (5-20), no perforated cell inactive or pinched out in any of the 200 realizations; spacing as in params2 (minimum 486 m, S03 INJ2-PRO2).
- 30 active cells have PORO = 0 (557: 18 cells, 569: 2, 601: 2, 627: 5, 734: 3), the sub-1e-8 GSG porosities written as 0 (`2026-10-27_real542_641_extraction_check/`), at i 102-139, away from the wells. Same kind as case 6 of param_clustering (zero-porosity warnings to check in the .out).

## Things to fix or record
- `0_submit_parallel_command.sbatch` is a copy of the params2 one: its post-check command in the comments has `--prefix DGSA_select_params2`; use `DGSA_select_params3` when chaining the post1 check. The job itself (array 1-800%190, STARS 2025.20, 8 CPUs) needs no change.
- Well control: v8 (and all 800 params2 dat files as they are now) contains the two-way recycling (`*WPRODGROUP 'INJ-GRP' *FROM 'PRO-GRP'`, `*GCONI 'INJ-GRP' *RECYCLE *WATER 1.0`), and the template log's v8 entry says so. DECISIONS 2026-10-23 still says "well control unchanged" and TODO still lists the two-way recycling as a pending v9 decision. Record the adoption, and which params2 runs used it.
