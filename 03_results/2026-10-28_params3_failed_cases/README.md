# DGSA_select_params3: the 7 runs that did not finish (2026-10-28)

Check (Sherlock job 49900624, `sherlock_post_check_out_sr3_files.py --prefix DGSA_select_params3`): 793 of 800 usable, all 800 sr3 files intact; largest mismatch of a finished case 1.55 % (402, S03). Script `params3_failed.py` (read-only; run statistics of all 800 cases from the slurm logs, `params3_run_stats.csv`).

| case | layout | param set | realization | PORO = 0 active cells | P_mean pct | failed | last messages |
|---|---|---|---|---|---|---|---|
| 16 | S01 | 16 | 557 | 18 | 4.5 | 2040.1 | PRO1 below min BHP, switched to BHP, step repeated |
| 86 | S01 | 86 | 627 | 5 | 2.5 | 2053.9 | PRO1 below min BHP, switch BHP/STW |
| 416 | S03 | 16 | 557 | 18 | 4.5 | 2051.4 | - |
| 486 | S03 | 86 | 627 | 5 | 2.5 | 2034.0 | INJ3 above max BHP, switched to BHP |
| 616 | S04 | 16 | 557 | 18 | 4.5 | 2039.2 | PRO1 switch BHP/STW |
| 686 | S04 | 86 | 627 | 5 | 2.5 | 2032.1 | INJ3 above max BHP, switched to BHP |
| 793 | S04 | 193 | 734 | 3 | 1.5 | 2053.4 | - |

All seven: FATAL "Too many consecutive timestep cuts. Convergence not achieved." (as in params2 and the first DGSA batch), 7-16 cuts. Same sets in the other layouts: 557 and 627 finished only in S02, 734 in S01-S03.

## The failures follow the PORO = 0 active cells, not the tightness
- The failing realizations are the three with >= 3 active cells of porosity 0: GSG porosity 0 < phi < 1e-8, written as 0 by `CMG_format_compress` (atol 1e-8; `2026-10-27_real542_641_extraction_check/`). 557: 18 cells (i 129-135, j 48-63, layer 20), 627: 5 (i 102-105, j 124-129, layer 13), 734: 3 (i 138-139, j 45-46, layer 12); 569 and 601 (2 cells each) finished in all layouts.
- 7 of 12 runs in these realizations failed, 0 of the other 788 (Fisher p 2e-14).
- Tightness alone does not explain it: the 9 other realizations with P_mean percentile <= 6 (556, 570, 581, 591, 598, 643, 645, 654, 722; including the two tightest, 643 and 654) finished in all 36 runs (Fisher p 1e-5 against 7/12). In params2 the failures were in tight realizations without such cells (`2026-10-24_params2_failed_cases/`), so tight + well-control switching may still contribute.
- STARS keeps the cells active: every run reports 401,735 active blocks (6 fewer than ACTID, the same in every realization, so unrelated), and the .out has no zero-porosity warning. Active cells with zero pore volume in a coupled flow-geomechanics model (porosity a function of mean stress) are a plausible cause of the Newton failures; not proven.
- The cells are far from the wells (i >= 102), and the runs fail when a well switches control (producer at min BHP, injector at max BHP), between 2032 and 2054.

## Options (human decision; changes the property files of 3 realizations)
1. Floor the porosity of active cells (e.g. phi >= 1e-4, or the realization's smallest non-zero value) when writing the property files, and rerun the 7 cases. Quick test: cases 686 and 486 fail earliest (2032, 2034; 10-13 min runs). Permeability there is already the 1e-5 md floor, so the flow is unchanged.
2. Write the GSG value exactly (`CMG_format_compress` with `atol=0`; TODO low priority). The values stay below 1e-8, so the pore volume stays near zero; less likely to help than 1.
3. Exclude the 7 runs (3 parameter sets in up to 3 layouts). They are among the tightest sets, so excluding them biases the low end, and S02 would keep sets the other layouts lose.

## Rerun set up (2026-10-28): option 1, porosity floor 1e-7
Human decision: floor the porosity of active cells and rerun the 7 cases. `02_code/scripts/pre_poro_floor_rerun.py DGSA_select_params3 16,86,416,486,616,686,793`:
- Floor 1e-7: active cells with porosity < 1e-7 set to 1e-7. 1e-7 is the smallest round value `CMG_format_compress` keeps (it writes values within 1e-8 of 0 as 0), and active cells at 1e-8 to 1e-7 already exist in 6 other realizations (20 cells) whose runs all finished, so only exact zeros are known to fail. Changed cells: 557: 55 (18 were 0), 627: 34 (5), 734: 17 (3); the others were 1.0e-8 to 1e-7. Pore volume added: negligible (1e-7 x about 2.7e4 m3 per cell). Permeability unchanged (1e-5 md floor).
- Files: `pre_sim_dat_files/data_properties_poro_floor/JD_GEOTHERMAL_{557,627,734}_PORO_floor1e-07.dat` (checked: no NUL, every value within 1e-8 of the floored array; one cell in 627 merged by the writer into a neighbouring 1.014e-7). The original PORO files are unchanged; 569 and 601 (2 zero cells each, all runs finished) were not floored.
- The original dat files and the failed outputs (.dat, .out, .sr3, .geo, slurm log) were moved (renamed, not copied; sr3 md5 still equal to the Sherlock list) to `DGSA_select_params3_dat_files/0_failed_runs_poro0/`. `params3_failed.py` now has to read the slurm logs of the 7 cases from there.
- New case<N>.dat: identical to the original except the PORO include line (`../data_properties_poro_floor/...`) and one comment line after it; CRLF kept.
- `0_submit_rerun_poro_floor.sbatch`: the batch sbatch with `--array=16,86,416,486,616,686,793`, job name rerun_poro_floor; the post check in its comments uses `--cases 16,86,416,486,616,686,793`, which merges the 7 into the existing summaries.
- The case list still names the original PORO file for these cases (the DGSA master is joined on it); the floor is recorded in the dat files and here.

## Rerun result (Sherlock job 49981357, post check 49981358): 1 of 7 finished
All 7 runs read the floored file (the include line is echoed in the .out). Post check: 794 of 800 usable; case793 (734, S04) finished normally (0 cuts, md5 in the list); the other 6 failed again with "Too many consecutive timestep cuts".

| case | realization | failed at (day), rerun | original | cuts, rerun |
|---|---|---|---|---|
| 16 | 557 | 6331 (2047/05) | 3697 | 8 |
| 86 | 627 | 9419 (2055/10) | 8720 | 10 |
| 416 | 557 | 6184 (2046/12) | 7804 | 15 |
| 486 | 627 | 1417 (2033/11) | 1469 | 8 |
| 616 | 557 | 4735 (2042/12) | 3377 | 12 |
| 686 | 627 | 711 (2031/12) | 765 | 7 |
| 793 | 734 | finished | 8562 | 0 |

- The floor moved the failure time (later in 3, earlier in 3) but did not remove it in 557 and 627. The failing step looks the same in all 6: a 0.005-0.05 day step, production rate drops to about a third, max temperature change -65 to -128 C and pressure change about 3.5 MPa in the cut step.
- Low tail of the active-cell porosity (`poro_low_tail.py`, `poro_low_tail.csv`, all 200 realizations): 557, 627 and 734 are the top 3 at every threshold from 0 to 1e-2 (e.g. < 1e-4: 734 739 cells, 557 603, 627 472; next 562 180; median 0). After the 1e-7 floor, 557 and 627 still have 87 and 37 active cells between 1e-7 and 1e-6 (734: 43), and the floored cells themselves still have near-zero pore volume. So the porosity tail is still the leading suspect, but 1e-7 was not enough; not proven (porosity is not in the sr3 output, `*OUTSRF *GRID *PRES *SW *TEMP`).
- A possible mechanism (not checked): with `*GCOUPLING 2` and Biot coefficient 1 the porosity change from the volumetric strain does not scale with the initial porosity, so cells with porosity ~1e-7 to 1e-4 can be driven to or below zero by strains of that size.
- `JD_GEOTHERMAL_557_PORO.dat` decoded short once over `Z:` (791,979 values) and correctly on the reread: a transient read error, not the file.

## Second rerun set up: floor 1e-3 (human decision, 2026-10-28)
`pre_poro_floor_rerun.py DGSA_select_params3 16,86,416,486,616,686 1e-3` (793 keeps its finished 1e-7 run):
- `data_properties_poro_floor/JD_GEOTHERMAL_557_PORO_floor1e-03.dat`: 1454 active cells raised to 1e-3 (0.36 % of active cells); `..._627_PORO_floor1e-03.dat`: 1136 (0.28 %). Written exactly (no cell merged), min active 1e-3, no NUL. Permeability unchanged.
- The 1e-7 reruns of the 6 cases (dat, .out, .sr3, .geo, slurm log) and `0_submit_rerun_poro_floor.sbatch` were moved to `DGSA_select_params3_dat_files/0_failed_runs_PORO_floor1e-07/` (the script now does this when a rerun with another floor is in place). The originals stay in `0_failed_runs_poro0/`.
- New case<N>.dat: original with only the include line changed (`..._PORO_floor1e-03.dat`) plus a comment line; CRLF kept. `0_submit_rerun_PORO_floor1e-03.sbatch`: `--array=16,86,416,486,616,686`, post check with `--cases` for the 6.

## Second rerun result (Sherlock job 49986266, post check 49986269): all 6 finished
All 6 read `..._PORO_floor1e-03.dat`, finished normally at 10957 days with 0 cuts (68-77 timesteps, 69-78 Newton cycles; 7-15 cuts before), mismatch 0.18-0.91 %, sr3 md5 equal to the list. Post check: 800 of 800 usable. So the near-zero porosity tail (below 1e-3, not only the exact zeros) caused the failures in 557 and 627.
- Mixed treatment left: 793 (734, S04) used the floor 1e-7; the other runs of these realizations used the unfloored files (557 and 627 in S02: cases 216, 286; 734 in S01-S03: 193, 393, 593). Each parameter set is compared across layouts in the stacked DGSA, so for consistency these 6 could be rerun with 1e-3 (the change is 0.3-0.4 % of active cells far from the wells, so the effect is expected to be small).

## Third rerun set up: same floor 1e-3 in every run of 557, 627, 734 (human decision, 2026-10-28)
`pre_poro_floor_rerun.py DGSA_select_params3 193,216,286,393,593,793 1e-3`:
- New `data_properties_poro_floor/JD_GEOTHERMAL_734_PORO_floor1e-03.dat`: 1786 active cells raised to 1e-3 (0.44 %). The 557 and 627 files were rewritten byte-identical (md5 unchanged), so the 6 finished 1e-3 runs still match them.
- The finished runs with the unfloored files (193, 216, 286, 393, 593) were moved to `0_finished_runs_poro0/`, the finished 1e-7 run of 793 to `0_finished_runs_PORO_floor1e-07/` (the script now sorts a replaced run into `0_finished_runs_*` or `0_failed_runs_*` by the slurm log); sr3 md5 equal to the list. These allow a floored vs unfloored comparison of the same set and layout.
- New case<N>.dat (only the PORO include changed, CRLF kept); `0_submit_rerun_PORO_floor1e-03.sbatch` with `--array=193,216,286,393,593,793`; the sbatch of the previous batch renamed to `0_submit_rerun_PORO_floor1e-03_batch1.sbatch`.
- After the rerun, all 12 runs of the three realizations use the floor 1e-3. The NPV profiles / energy-water csv and the dFST area integral of these 6 cases still belong to the old runs and have to be recomputed with overwrite.

## Third rerun result and output check (Sherlock job 49992487, post check 49992491)
All 6 finished normally with 0 cuts; post check 800 of 800 usable. The human then reran NPV (post2), the dFST area integral (`--overwrite`, all 800) and post4. `check_floor_rerun_outputs.py` (independent check, output `floor_rerun_outputs_check.csv`): no problems.
- Exactly the 12 runs of 557, 627, 734 include `..._PORO_floor1e-03.dat`; every other dat file includes the original PORO file of its case-list row. All 12 sr3 md5 equal the list.
- Profiles re-extracted from the 12 new sr3 = the energy/water csv; NPV recomputed with the post2 settings = npv_summary (max rel diff 2e-16); I recomputed = area-integral summary (2e-8, csv rounding). The other 788 cases: NPV and I equal the previous values exactly (so the overwrite reproduced them).
- Floor effect (replaced finished run vs floor 1e-3, same set and layout):

| case | realization, layout | NPV old -> new (MM$) | I_ΔFST old -> new (km²) |
|---|---|---|---|
| 193 | 734, S01 | -127.4 -> -127.3 | 0.0152 -> 0.0146 (-4 %) |
| 216 | 557, S02 | -110.0 -> -108.8 (+1.1 %) | 0.0170 -> 0.0093 (**-46 %**) |
| 286 | 627, S02 | -179.4 -> -179.4 | 0.00349 -> 0.00349 |
| 393 | 734, S02 | -220.7 -> -220.7 | 0.00132 -> 0.00134 (+2 %) |
| 593 | 734, S03 | -220.2 -> -220.2 | 0.00555 -> 0.00578 (+4 %) |
| 793 | 734, S04 (old: floor 1e-7) | -220.4 -> -220.4 | 0.00108 -> 0.00108 |

  NPV is unaffected; I_ΔFST mostly within a few %, but case 216 drops by almost half: the floor can change the fault loading where many low-porosity cells are (not investigated).
- DGSA redone on all 800 runs: `2026-10-28_dgsa_params3_stacked_block_permutation/` (outputs replaced).

## Why the floor changed I_ΔFST of case 216 by -46 % (2026-10-28, human request)
Scripts (read-only): `case216_floor_effect.py` (fault cells; `case216_floor_effect.csv`, `case216_floor_effect.log`), `case216_floor_effect_wells.py` (well histories, pressure/temperature on the faults; fields to the scratch npz), `case216_floor_effect_stress.py` (stress components), `case216_floor_effect_layers.py` (layer means), `params3_balance_errors.py` (balance errors of all 800 runs; `params3_balance_errors.csv`). Unfloored run = `0_finished_runs_poro0/case216` (121 timesteps, 8 cuts), floored = `case216` (80 timesteps, 0 cuts).

1. **Not a local effect of the floored cells.** The 1454 floored cells of 557 are >= 408 m from any fault cell (median 1.4 km; 20 within 500 m, all of fault1) and >= 1.2 km from every S02 well. The I loss (0.0170 -> 0.0093 km²) is spread over all of fault1, every layer 2-22 (-0.00015 to -0.00052 km² per layer), 3690 cells lose, 914 gain a little; dFST at 2030 is identical in both runs.
2. **The whole reservoir ends in a different state.** At 2060 the floored run is 134 kPa higher in pressure on average (about +190 kPa in every reservoir layer 5-20, 5-95 % 0 .. 213 kPa; 14 % of cells lower) and 0.22 C warmer (field mean cooling 2030-2060: unfloored -0.45 C, floored -0.23 C; the thermal front near INJ2 differs by up to 28 C at (63, 91, 16)). The runs are identical to 1e-8 until 2033 and diverge slowly from 2034 (yearly water 2060: floored +1.7 %; cumulative energy +1.1 %; PRO2 ends on BHP control unfloored, on rate control floored).
3. **The I change follows the field state, not the local pressure.** On fault1 the floored run has *more* pressure increase (dP 2030-2060 mean +194 vs +39 kPa) yet *less* loading, because its shear traction falls (tau -25 vs +43 kPa; sigma_n' -162 vs -27 kPa; FST +0.0012 vs +0.0019). The field-wide stress change differs accordingly: max principal effective stress +152 kPa (unfloored) vs +25 kPa (floored). Within a run dFST follows dP on the fault (Spearman +0.68); between the runs d_dFST is uncorrelated with d_dP and d_dT (R² 0.00). So I_f for this case is the geomechanical response to a ~200 kPa field depletion caused by a ~0.4 C field cooling, and halving that depletion halves I.
4. **The unfloored run is the anomaly, not the floored one.** Cumulative energy balance at 2060 (STARS table): the "error" of the 800 params3 runs is systematic, 0.632 x (net extracted energy) - 1.4e15 J (R² 0.96; median 4.3e16 J, 0.27 % of the energy in place; Spearman with NPV +0.97-0.98 in every layout), with a residual std of 3.5e15 J. Unfloored 216: error 6.6e15 J, residual -8.1e15 J = **-2.3 sigma**, the reservoir lost 1.89e16 J for 2.55e16 J extracted; floored 216: 1.62e16 J, residual +1.2e15 J (+0.3 sigma), lost 0.97e16 J for 2.59e16 J extracted, in line with the batch (and with set 16 in S01/S03/S04: residuals +1.1e15 to +2.7e15). The other five replaced/floored pairs are within 0.3 sigma of each other (193, 286, 393, 593, 793) and their I changed 0-4 %. Material balance errors (water 0.02 %) are the same in both runs.
5. **Reading.** The unfloored run of 216 cooled the reservoir about twice as much as every comparable run for the same extraction, a 9e15 J (about 0.1 C) excess that the energy table books as a smaller "error". It is the run with 18 active zero-porosity cells and 8 timestep cuts, in the realization whose other three layouts failed; the floored run has no cuts and a normal energy budget. The internal cause (zero-pore-volume cells in the coupled porosity update, or the repeated cut steps around the PRO2 control switches 2030-2034) is not identified; porosity is not in the sr3. The 18 zero cells keep P = 24434 kPa throughout (10 MPa below their neighbours' 34 MPa) and a constant temperature in the unfloored run.
- Consequence for the DGSA: the floor removed an anomalous run; the new I of 216 (0.0093 km², S02 median 0.021) is the one to use. More generally I_f on weakly loaded faults is a small signal (mean dFST 0.002-0.004) set by the field-average depletion of a few hundred kPa, so it is sensitive to anything that changes the field energy budget by ~1e16 J; within a layout I is only weakly related to the run-specific energy residual (Spearman -0.33 in S02, |r| <= 0.16 elsewhere), so this is not a general problem in the batch.
