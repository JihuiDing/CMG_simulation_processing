# 2026-10-13 review of `post2_calculate_npv.ipynb` / `calculate_npv.py` against the economic model

Economic model: `01_data/geothermal_Vienna/raw/economic_model/` (`Techno-economic_model_parameters.xlsx`, `screenshot_NPV_equation.PNG` = equation (2), `screenshot_well_segments.PNG` = Figure 3).
Code: `02_code/src/calculate_npv.py` (v1.7, identical to the copy in `Z:/jding/project_OMV_geothermal/well_placement_optimization_GA/ga_simulations/`), notebook last run on `sim_gen_000` (200 GA cases).

## Matches the model

- Parameters (`EconParams`) equal the spreadsheet: T = 30 yr, gamma = 0.0686, 0.04 $/kWh, 2500 $/m drilling, 125 MM$ facilities, 5000 $/m flowline, 200 k$/well/yr, 0.22 $/m3 water, 6 %/yr facility O&M.
- NPV = -CAPEX_wells - CAPEX_facilities + sum_{t=1..30} (REVENUE(t) - OPEX(t)) / (1 + gamma)^t, with CAPEX undiscounted at t = 0 and annual periods t = 1..30 (2030-01-01 to 2060-01-01). This is equation (2).
- Well length follows Figure 3: 1000 m vertical lead, a straight deviated section to the reservoir top at the well's (i, j), and a vertical section to the base of layer 20.
- Revenue = net thermal energy (produced - injected enthalpy, same *TEMR reference) x price. PJ -> kWh conversion correct. OPEX = 6 wells x 200 k$ + 0.22 $/m3 x produced water + 6 % x 125 MM$.
- Independent recomputation (my own code, spreadsheet values, equation (2), Figure 3) of cases 1, 4, 183 and 24 of sim_gen_000 reproduces `0_npv_summary.csv` exactly: well length, flowline length and NPV (e.g. case1 144.899 MM$, case24 -308.780 MM$).
- Layer faces reconstructed from cell centres differ from the exact corner-point faces by at most 5 m per scheme (about 19 km of well), which is negligible.
- Grid file used by the notebook (`data_other/JD_geothermal_coor&fault.npy`): x, y, z identical to the repo's `processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy`.

## Issues

1. Flowline CAPEX (model interpretation; largest effect). The code charges 5000 $/m x the sum of map-view distances from the shared pad to every well (23.5-44.1 MM$ per case; 29.4 MM$ for case1). But Figure 3 drills every well from the surface facility, so the horizontal offset is already paid for as drilled length. The spreadsheet calls the item an "inter-facility flowline", and the paper text says "CAPEX_facilities is constant". Both point to a fixed (or zero, with one facility) flowline, not one that grows with well offset. As implemented, the horizontal offset is paid twice (drilling + flowline), which favours compact layouts in the GA. Needs confirmation from the source.
2. Facility O&M base. The code's CAPEX_facilities includes the flowline, but O&M uses 6 % of the 125 MM$ fixed cost only (`om_includes_flowline=False`). This is consistent with "CAPEX_facilities is constant" if the flowline is not a facility cost; it resolves together with 1.
3. Assumptions to confirm (small or no effect): water handling charged on produced volume (injected is within 1.5 %; under 0.5 MM$ PV); the energy price applies to heat (net thermal energy), not electricity.
4. Notebook not set up for this repo: paths are relative to the GA folder (`data_other/`, `sim_sampling/`, `sim_gen_000/`); no `sys.path` to `02_code/src`; `load_grid` requires 4 columns, but the repo grid has 6; it does not use the per-case `use_case` from `post1_check_out_sr3_files.ipynb`; module named `calculate_npv.py`, not `post_` like the other post modules.
5. Fault ids in the GA grid file are shifted (follow-up check, 2026-10-13). The 2026-07-11 version of `JD_geothermal_coor&fault.npy` has the correct x, y, z, but its fault-id column is the correct one shifted by +2 cells in i (about 100 m east). The shifted cells overlap the correct ones 100 % after (di, dj) = (-2, 0). The first two cells hold 8 and 2026, which look like two header numbers read as data, shifting the flattened array by 2. Checked against the fault faces CMG uses (`transf_fault0/1.dat`): the 2026-07-11 copies mark 0 % of them; the 2026-07-14 `github_geothermal/postCMGsim/results/Vienna_geothermal/coor_fault/JD_geothermal_coor&fault.npy` and the 2026-08-11 `JD_geothermal_coor&fault&dip.npy` (this repo and `project_geothermal_well_placement_optimization/01_data/raw/sim_grid/`) mark 100 %.
   - Shifted copies (2026-07-11): `well_placement_optimization_GA/data_raw/` and `ga_simulations/data_other/` (identical), `CMG_simulations/`, `CMG_simulations/0_base_model_JD_grid/4_sims/batch/`, `CMG_simulations/validation_NPV/`.
   - Simulations: not affected. CMG reads faults from the `transf_fault*.dat` include files, which are correct.
   - NPV: costs not affected (x, y, z are correct); only the map plot and `fault_ids_penetrated` use the column.
   - GA: affected. `ga_step.py` loads the fault cells from this file for the well-to-fault distances and writes `ga_run/fault_cells.csv` (2026-09-27), the cells used for the fault-slip-tendency constraint. None of its 16,422 cells are CMG fault-face cells; they lie about 2 cells (95-160 m median, up to 390 m) east of the real fault zones.

## Issue 4 fixed (2026-10-13)

`post_calculate_npv.py` (renamed from `calculate_npv.py`), `extract_energy_water_from_sr3.extract_case_checked`, and `post2_calculate_npv.ipynb` rewritten for this repo; see `06_logs/change_log.md`. Checks:
- On the sim_gen_000 inputs, the module output equals `0_npv_summary.csv` on all 65 original columns (now computed with the correct grid file; costs do not use fault ids).
- The notebook was run end to end on the param_clustering results (save folder redirected to a scratch folder), 106 s: 192 cases; case79 and case175 skipped from the check summary (`npv_note` gives the reason); 190 profiles extracted, all reaching 2060-01-01; 190 NPVs: min -290, median -15, max 177 MM$, 90 positive; best case165, worst case62. Layout 1 mean -55 MM$, layout 2 mean -37 MM$. These values use the current flowline definition (issue 1 open).
- The sim_gen_000 energy files of cases 49, 65 and 81 were incomplete (single 2030 row) because of a bad read at extraction; re-reading the same sr3 gives full tables. Those three GA cases therefore had no NPV in `0_npv_summary.csv` although their runs finished.
- Tests: `02_code/tests/test_post_calculate_npv.py` (3, including an NPV computed by hand); all 34 tests pass.

## Issues 1-3 resolved (2026-10-14)

The human decided: no inter-facility flowline (one surface facility; the source study had two surface locations connected by a pipeline), water handling on produced water, energy price = heat price for district heating with no heat-to-electricity conversion. Implemented in `post_calculate_npv.py` v1.9 (`inter_facility_flowline=False` by default) and the notebook; results in `03_results/2026-10-14_npv_vienna_assumptions/`.
