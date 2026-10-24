# 2026-10-14 NPV with the Vienna economic assumptions (param_clustering)

Follow-up of `03_results/2026-10-13_npv_review/` (issues 1-3), after the human's decision of 2026-10-14 (`00_project/DECISIONS.md`):
1. **Inter-facility flowline: none.** The source study (Ryan's case) had two surface locations connected by a pipeline. Here there is one surface facility, close to the planned Vienna setup.
2. **Water handling** is charged on the produced-water volume.
3. **Energy price** = price of the heat delivered for district heating. The surface facilities have a heat exchanger and no power generation, so there is no heat-to-electricity conversion.

## Code

- `02_code/src/post_calculate_npv.py` v1.9 (md5 `ed89a9ad6d413b7570ab4da221b03f5b`): new `EconParams.inter_facility_flowline`, default `False` (flowline length and CAPEX = 0). `True` gives the v1.8 flowline (facility -> well map-view distances × 5000 $/m). CLI flag `--inter-facility-flowline`. Points 2 and 3 were already implemented that way (`water_basis="produced"`; revenue = net thermal kWh × 0.04 $/kWh, no efficiency factor). They are now stated in the module, `EconParams` and the notebook.
- `02_code/notebooks/post2_calculate_npv.ipynb` (md5 `dc5e61ba6662e79ecb6128a33e268d5c`): assumptions in the introduction and the conventions table; Step 0 `params = EconParams(inter_facility_flowline=False)` and a print of the assumptions in use; "heat price" in Step 4; Step 7 lines described as well paths (no surface flowline).
- `extract_energy_water_from_sr3.py` md5 `2394617bba5fafc9960b5cb7bc9206f4` (unchanged).
- Tests: `02_code/tests/test_post_calculate_npv.py`. The hand-computed NPV now uses a profile with re-injected heat and an injected water volume different from the produced volume, so it checks that revenue uses the net heat and water handling only the produced volume. A new test covers `inter_facility_flowline=True`. All 39 tests pass.

## Run

The notebook was executed end to end, unchanged except for `save_folder_path`, which was redirected to a local scratch folder, on `param_clustering_dat_files` (192 cases; 111 s). Case 79 and case 175 were skipped from the check summary. 190 profiles were extracted, all reaching 2060-01-01, and 190 NPVs computed. The same profiles were also evaluated with `inter_facility_flowline=True`.

Files:
- `param_clustering_npv_summary.csv`: the notebook's Step 3 output (192 rows; `npv_note` for 79 and 175).
- `compare_npv_flowline.csv`: NPV per case with the v1.8 flowline and without it, the flowline CAPEX, and the ranks.

## Results

| | with flowline (v1.8) | no flowline (v1.9) |
|---|---|---|
| NPV min / median / max (MM$) | -289.9 / -15.0 / 176.7 | -258.6 / 16.2 / 207.5 |
| positive NPV | 90 of 190 | 105 of 190 |
| best / worst case | 165 / 62 | 165 / 158 |
| mean NPV layout 1 / layout 2 (MM$) | -55.4 / -37.1 | -23.8 / -6.3 |
| CAPEX layout 1 / layout 2 (MM$) | 205.13 / 204.16 | 173.52 / 173.36 |
| median break-even heat price ($/kWh) | 0.0418 | 0.0380 |

- The v1.8 run reproduces the 2026-10-13 numbers exactly.
- Per case, NPV(new) - NPV(old) = the v1.8 flowline CAPEX to within 5e-8 $: 31.61 MM$ (layout 1, 6,323 m) and 30.80 MM$ (layout 2, 6,161 m). It is a constant per layout, because O&M did not include the flowline. Energy, water, revenue, OPEX and well CAPEX are identical between the runs.
- Ranking: only the small layout difference (0.81 MM$) changes ranks, by at most 2 places. The worst case moves from 62 to 158, the same parameter set (62) in the other layout; they differ by 0.3 MM$.
- Water: `water_m3` equals the produced volume of each profile (relative difference < 3e-16); injected/produced ratio 0.985-1.000, so the choice of basis changes little here. Water handling is a median 19 % of PV(OPEX).
- Energy: `net_energy_PJ` equals produced - injected enthalpy of each profile.

## Notes

- The CAPEX difference between the two layouts falls from 0.97 to 0.16 MM$ (drilling only): 0.81 MM$ of it was the flowline. The v1.8 flowline charged the horizontal offset twice (drilled length + flowline), which favoured compact layouts.
- The GA's own copy of the NPV code (`Z:/jding/project_OMV_geothermal/well_placement_optimization_GA/ga_simulations/calculate_npv.py`, v1.7) was not changed and still includes the flowline. Any GA fitness computed with it includes the double-counted offset (TODO).
- The official output has not been written; run the notebook to produce it. Since 2026-10-14 the notebook writes into the dat/sr3 folder (`0_<name_prefix>_npv_summary.csv`, `0_<name_prefix>_energy_water_csv/`) instead of `processed/post_npv/`.
