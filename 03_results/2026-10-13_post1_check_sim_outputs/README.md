# 2026-10-13 refactored post1 check notebook (.out + sr3)

Code: `02_code/src/post_check_sim_outputs.py`, `02_code/notebooks/post1_check_out_sr3_files.ipynb`, tests `02_code/tests/test_post_check_sim_outputs.py` (all 31 tests pass). Original notebook archived as `02_code/notebooks/delete_notebooks/261013_post1_check_out_files.ipynb`.

Runs (notebook executed end to end; save folder redirected to a scratch folder, summaries copied here):

1. Example results (`processed/pre_sim_dat_files/example_sim_results`, 20 cases), 47 s. .out check: 0 flagged. sr3 check: case2, 14 and 16 have NUL blocks and are unreadable. 17 of 20 usable. `example_sim_check_summary.csv`
2. Same, with a reference md5 list in which case3 was altered by hand: case3 is reported as differing and marked not usable (16 of 20). The md5 of case1 equals an independent `hashlib` calculation.
3. All 200 cases of `Z:/jding/project_OMV_geothermal/well_placement_optimization_GA/ga_simulations/sim_gen_000`. `sim_gen_000_sim_check_summary.csv`, `sim_gen_000_sr3_md5_list.txt`
   - .out: identical to the existing `sim_gen_000/0_out_summary.csv` (200 rows). 1 flagged: case126, which stopped at 2050 and whose sr3 also ends at 2050.
   - sr3: 29 with NUL blocks, the same set as the 2026-10-12 scan. 14 of them are unreadable; 15 (cases 24, 31, 48, 49, 81, 93, 107, 119, 136, 137, 146, 161, 174, 186, 199) read without error because the damage is in data the check does not use (e.g. grid geometry arrays).
   - 170 of 200 cases usable (29 sr3 + case126).

Design choice: a sr3 with NUL blocks is marked `use_case = n` even when all checked data read, because the damage could sit in data a later analysis uses. The extractor would still raise on a damaged chunk, so using the 15 readable ones for the checked properties is safe, if needed.

The md5 list here comes from the Oak copies, so it records their current state; it is not proof that they match the Sherlock originals. Compare with an md5 list made on Sherlock (`reference_md5_list_path`).
