# 2026-10-13 param_clustering: failed cases 79 and 175

Data: `processed/pre_sim_dat_files/param_clustering_dat_files/` (192 runs, Sherlock, STARS 2025.20); check summary `0_param_clustering_sim_check_summary.csv` (190 usable).

## Facts

- Case 79 (layout 1) and case 175 (layout 2) use the same parameter set: param_id 79, realization JD_GEOTHERMAL_193. Every other parameter set ran to 2060 in both layouts.
- Case 79 on Sherlock: cancelled by the 2 h Slurm time limit at 2050-08-11 after 538 time steps, with dt of about 0.002 day (`slurm-47556009_79.out`). The human's local rerun (STARS 2024.20, Windows; stopped by the human 2026-10-13) collapsed in the same way at 2051-09-14 (dt 0.003 day, 289 steps in the sr3). During the collapse, the maximum pressure change per step stays at about ±504 kPa, alternating in sign, and the maximum temperature change is about 0.1 C.
- Case 175: fatal error "Too many consecutive timestep cuts", step 74 at 2058-04-02, after 365-day steps from about 2052. The failing step shows a -3.4e3 kPa / -118 C maximum change.
- sr3 files of both runs are intact (no NUL blocks, readable). Grid output exists at 2030-01-01 only, because the template writes grid results at 2030 and 2060. Well time series run to the failure.
- Wells: all 3 injectors are at the 30,000 kPa maximum BHP from the first days in both cases. Total injection is about 9,100 m3/d (case 79) and 5,200 m3/d (case 175), against 30,000 m3/d allowed. There is no change of well control at any time, and rates and BHP are smooth through the collapse. The instability is not at a well.
- Initial POROS in the sr3 equals the input PORO of realization 193 (max relative difference 0.6 %); PERMI equals the input PERMX.
- Realization 193 vs the 96 realizations: mean porosity 0.072 (12th percentile); 2,058 active reservoir cells with porosity < 0.01 (96th percentile), 504 < 0.001, 59 < 1e-5 (minimum 9.3e-8); geometric mean permeability 6.6 md (8th percentile). These near-zero-porosity cells are at least 9-10 cells (about 450-500 m) from any well, in both layouts.
- Parameter set 79: Temp_grad 94th percentile (hot reservoir, largest contrast with the 30 C injection), Sv 2nd percentile (most compressive), E 10th percentile. The other CMG parameters are mid-range.
- Other realizations with many near-zero-porosity cells (156, 160, 203, 125, 151) ran fine in both layouts. Near-zero porosity alone is not enough to cause the failure.

## Interpretation before the diagnostic rerun (superseded, see below)

Both runs fail late (2050-2058), not at the start, and the wells are calm. This points to a reservoir/geomechanics instability that starts once the cooled or pressurised region reaches particular cells. A rough thermal-front estimate (about 1/3 of the injected 2e7 m3 per injector over 20 years, 290 m thickness) gives a radius of several hundred metres, comparable to the distance to the nearest near-zero-porosity cells. Stress-dependent porosity (`*GCOUPLING 2`) in cells with almost no pore volume, under the most compressive Sv and the largest cooling, is the most likely candidate. This cannot be confirmed from the existing sr3, which has no grid data near the failure.

## Recommended next steps

1. Diagnostic rerun of case 79 with grid output (PRES, TEMP, POROS, stresses) at 2049-01-01, 2050-01-01, 2051-01-01 and 2051-09-01 to locate the oscillating cells, and check whether they are the near-zero-porosity cells.
2. If confirmed: give porosity a floor, or make cells below a threshold null. This changes the input geology, so it must be applied to all realizations, and the affected runs repeated (methodology decision for the human).
3. Alternatively, numerical settings for these two cases (`*GCUPDATE 1`, smaller `*DTMAX`, pressure norm), checked on 2-3 cases that ran fine, to show that their results do not change.
4. If excluded: note that parameter set 79 is not a random failure (hot, most compressive Sv, soft, tight), so excluding it may bias fault-slip risk estimates low.

## Diagnostic rerun of case 79 (human, 2026-10-13; grid output added at 2049-01, 2050-01, 2051-01, 2051-09; original dat kept as `case79.dat.bak`)

Facts:
- The run ends with a FATAL error at 2051-02-16 (step 352): "A block attached to an aquifer is too close to steam conditions", block (1,104,9). Before that, dt is about 0.002 day, with the maximum pressure change alternating +500/-500 kPa and the maximum temperature change alternating +30/-20 C; the last step shows a water saturation change of -1.
- Block (1,104,9) at 2051-01-01 is normal (23,677 kPa, 94.6 C, porosity 0.12, 230 md). "Steam conditions" (about 380 C at that pressure) is the result of diverging Newton iterations, not physical boiling.
- Aquifer (`*AQUIFER *BOUNDARY`, semi-analytical, radial infinite, thermal): attached to 161 grid-edge blocks in only 7 columns ((1,104), (1,105), (1,106), (50,248), (51,248), (51,1), (139,45)); contact area 2.77e5 m2. Cumulative water from the aquifer to the reservoir: 2.26e10 gmol (2049), 2.85e10 (2050), 3.98e10 (2051), accelerating.
- North tip of the model (i 45-58, j 231-248, layers 5-11), about 6 km from the wells: pressure rises steadily. Median +3.0 MPa (2049), +4.5 MPa (2050), +5.9 MPa (2051); 384 cells rise more than 7 MPa, maximum +25 MPa (48.6 MPa) in the aquifer-attached columns (50,248) and (51,248), and the rise decreases away from them (j = 248: 25 MPa ... j = 240: 12 MPa). 48.6 MPa exceeds every initial pressure in the model (deepest about 43 MPa) and the injector BHP limit (30 MPa).
- Total mean stress there changes by only +1.3 MPa while effective mean stress falls by 4.6 MPa, so the pressure rise is from added fluid, not mechanical loading. Effective mean stress reaches -2.8 MPa (tensile).
- No such build-up in the other cases checked, including realizations with an equally tight north tip (160, 203, 199) and realization 112: north-tip pressure change -0.8 to +0.3 MPa by 2060.
- Realization 193's north tip is tight: geometric mean permeability 3.1 md (2nd percentile of the 96 realizations; median 83 md); 3.2 md in the edge columns (1st percentile).
- The near-zero-porosity cells (earlier hypothesis) are not involved: the pressurised cells have porosity 0.03-0.10.

Interpretation (strong evidence, not proven): the semi-analytical boundary aquifer keeps supplying water through the north-edge connection into a tight region that cannot drain it. Pressure there climbs above anything physical, and eventually the solver diverges at an aquifer-attached block. A semi-analytical (convolution) influx can keep flowing after the block pressure has recovered, which would explain pressure above the aquifer's initial pressure; this is the most likely mechanism but not verified. Case 175 (same realization) probably fails the same way (its sr3 has no grid data after 2030, so not checked).

Recommended test: rerun case 79 (and 175) without the aquifer, and with `*AQMETHOD *FETKOVITCH` instead of `*SEMI-ANALYTICAL`. If the run reaches 2060 without the aquifer, the aquifer is confirmed as the cause. Then rerun 2-3 good cases with the chosen setting to measure its effect on the results (the aquifer influx, about 7e5 m3 by 2051, is small next to 3e8 m3 injected).

Wider point: with `*BOUNDARY`, the aquifer is connected only at the few columns where active cells touch the rectangular grid edge, not along the real model boundary (most edge columns are null). This applies to all 192 cases.

## Aquifer tests on case 79 (human, 2026-10-13; grid output at 2030/40/50/60)

| run | change to the original dat | result |
|---|---|---|
| `case79_no_aquifer` | `*AQUIFER` block commented out | finished 2060-01-01 ("Stopping end time reached"), 132 steps, about 1.5 h |
| `case79_aquifer_f` | `*AQMETHOD *FETKOVITCH` instead of `*SEMI-ANALYTICAL` | FATAL "too many consecutive timestep cuts" at 2041-01-20; the failing step shows -3.5e3 kPa / -118 C, the same signature as case 175 |
| `case79` (rerun with extra dates) | none (semi-analytical) | FATAL at an aquifer block, 2051-02-16 |

- Without the aquifer, the north tip behaves like the other realizations: pressure change -0.4 MPa (2040) to -0.65 MPa (2060); field maximum pressure stays at the initial 42.5 MPa.
- Fetkovich at 2040 (last grid output before its failure): all aquifer-attached blocks are physical, within 354 kPa and 0.07 C of the no-aquifer run, and within about 110 kPa of their initial pressure. The north tip does not build up. The failing step (2041-01-20) is not in the sr3, so the block where Fetkovich fails is not identified.
- The aquifer, as set up, is one aquifer for 7 grid-edge columns spanning 23-41 MPa and 93-158 C (Fetkovich reports a thickness of 979 m and an effective reservoir radius of 45 m).

Conclusion: the boundary aquifer causes the failures of parameter set 79 (realization 193). Without it, case 79 runs to 2060. With the semi-analytical method, the north-edge connection (50/51,248) keeps supplying water to the tight north tip until the pressure exceeds anything physical; with Fetkovich the run fails earlier and suddenly, at an unidentified block. Pinning down the Fetkovich block would need grid output every time step from about 2040-12 (e.g. `*WSRF *GRID 1` after a `*DATE 2040 12 1` card).

Options:
1. Remove the aquifer from all 192 cases and rerun them (consistent; the current aquifer connects only at 7 arbitrary grid-edge columns).
2. Run cases 79 and 175 without the aquifer and keep the other 190, after measuring the effect of the aquifer on 2-3 cases that ran fine (with and without the aquifer: energy, NPV, pressure/stress near the faults). Acceptable only if that effect is negligible, and must be documented.
3. If a lateral aquifer is physically intended, define it on the real model boundary (explicit block lists, separate aquifers by depth/temperature), then rerun all cases.

## Boundary condition review (2026-10-14; STARS 2024.20 manual in `01_data/geothermal_Vienna/raw/CMG_resources/`)

Current definition (all 192 dat files): `*AQUIFER *BOUNDARY`, `*AQMETHOD *SEMI-ANALYTICAL`, `*AQGEOM *RADIAL *INFINITE`, `*HFPROP 2926750.0 264476` (aquifer properties otherwise defaulted). From the `*AQUIFER` page:
- `*BOUNDARY` defaults to `*GRID_EDGE`: connections only where the grid-edge block itself is active. Here that is 7 columns (161 blocks), not the outline of the model. `*RESBND` (= `*RES_EDGE *BOUNDARY`) searches inward from each grid edge to the first non-null block, i.e. connects along the reservoir outline.
- `*AQLEAK` defaults to `*OFF`: "no leakage is allowed" from the reservoir into the aquifer. The aquifer can only add water.
- Aquifer properties default to pore-volume-weighted averages over the connected blocks; the manual "highly recommend[s]" entering them.
- "The aquifer models of this section are intended mainly for drawdown pressure maintenance ... Where flow reversal is significant ... it is recommended that aquifers be modelled at least partially using water-filled grid blocks."
- The initial aquifer pressure and temperature of each connection are taken from the associated block, so the connections start in equilibrium.

No aquifer = closed (no-flow) boundary. Pressure change at the lateral edge of the active reservoir (layers 5-20) by 2060: case79_no_aquifer median 279 kPa (max 845); case1 154 (525); case97 185 (684); case165 38 (156). The edge median equals the field median in each case, i.e. part of the response is a field-wide pressure shift, so the boundary condition matters at the 0.1-0.8 MPa level near the edges.

Ways to approximate an open/constant-pressure boundary in STARS:
1. `*AQUIFER *RESBND` + `*AQLEAK *ON` (two-way flow) with a large aquifer (`*FETKOVITCH` with a large R-ratio or `*AQPROP-FET` productivity index, or `*CARTER-TRACY` infinite). Per-connection initial P and T are hydrostatic and consistent. Caveat: analytical aquifers are meant mainly for inflow.
2. `*AQMETHOD *PRES` + `*AQPRES` table: influx = PI x (P_aq - P_res), a true fixed-pressure boundary. One pressure per aquifer, so for connections spanning about 2.1-4 km depth (23-41 MPa) it needs one aquifer per depth band/layer, each with its own initial pressure, plus `*AQLEAK *ON`.
3. Pseudo-infinite boundary blocks: `*VOLMOD` multiplier (e.g. 1e3-1e5) on the outermost ring of active blocks. Hydrostatic, two-way, holds temperature as well (bulk volume, so rock heat too). The manual warns of "subtle negative side effects": the `*TOTRES` convergence average is dominated by the large blocks (use `*MAXRES` or `*VARONLY`), and the large heat capacity can hold temperatures unrealistically.
4. Numerical aquifer `*AQUNUM` / `*AQUCON`: water-filled blocks attached to chosen faces; the most accurate per the manual, more set-up.
5. Extending the grid with water-filled cells beyond the current model edge: most physical, but a geomodel change.

Which boundary is realistic depends on the geology at the model edge (sealing faults, or a continuous aquifer). This is for the human to decide.

## Option C set up for testing (2026-10-14)

- Code: `02_code/src/pre_generate_boundary_volmod.py` (`outer_ring`, `write_volmod_include`, `boundary_dat_text`); `02_code/scripts/pre_make_boundary_test_dats.py`; tests `02_code/tests/test_pre_generate_boundary_volmod.py` (all 38 tests pass).
- Ring: active blocks in layers 5-20 with a lateral neighbour outside the model (inactive and connected to the grid exterior); interior inactive holes are excluded. 8,624 blocks (539 columns x 16 layers), identical from the sr3 active set and from the null/pinch-out files. No fault cells; at least 1,619 m (layout 1) / 1,863 m (layout 2) from any well.
- Include files: `processed/pre_sim_dat_files/data_gridfiles/261014_JD_geothermal_volmod_ring_1e3_VOLMOD.dat` and `..._1e4_VOLMOD.dat` (792,856 values; multiplier exactly on the ring, 1 elsewhere).
- Test dat files in `processed/pre_sim_dat_files/boundary_test_dat_files/`: case79 (volmod1e3, volmod1e4), case175 (volmod1e3), case1 and case165 (closed, volmod1e3). Changes against the original dat: the aquifer lines are commented out; for volmod, `*VOLMOD *ALL` + include after the pinch-out include and `*NUMERICAL` / `*CONVERGE *MAXRES 1.0e-3` before `*GEOMECH`; the 2040 and 2050 output dates are switched on (output only).
- To check after the runs: case79/175 reach 2060; ring pressure and temperature change small (1e3 vs 1e4); case1/165 energy and NPV against the originals (aquifer) and closed; stresses next to the ring look normal (VOLMOD effect on geomechanics not known).

## Boundary test results (Sherlock job 47799180, STARS 2025.20, 2026-10-14)

| run | result | time | Newton cycles / cuts |
|---|---|---|---|
| case79_volmod1e3 | finished 2060 | 34 min | 550 / 17 |
| case79_volmod1e4 | FATAL "too many consecutive timestep cuts" at 2035-12-25 (-3.1e3 kPa / -118 C, same signature as case175 original and case79 Fetkovich) | 16 min | - |
| case175_volmod1e3 | finished 2060 | 29 min | 426 / 16 |
| case1_closed / case165_closed | finished 2060 | 11 / 16 min | 59 / 0, 67 / 0 |
| case1_volmod1e3 / case165_volmod1e3 | finished 2060 | 33 / 44 min | 440 / 22, 456 / 16 |

The comparisons are at 2060, against the original param_clustering runs (aquifer).

- VOLMOD x1e3 holds temperature on the ring (|dT| max 0.01-0.02 C, against 1-2 C closed) but not pressure. Ring |dP| median is 74-163 kPa (max 216-520), similar to the closed boundary. Ring dP equals the dP 1 and 5 rows inland (within 1-21 kPa), so there is no gradient toward the boundary. In case 1 the field-wide drop (-160 kPa) is already there at 2040 and stays constant to 2060, with effective mean stress rising by the same amount (total mean stress almost unchanged).
- Far-field pressure drift over the 190 param_clustering runs: -326 to +69 kPa (median -95). No CMG parameter correlates with it (|r| <= 0.14). It depends on layout and geology (same parameter set in the two layouts: r = 0.54, median difference 115 kPa).
- VOLMOD changes the near-well solution, although the well volumes are the same (case165 within 0.04 %; case1 2-4 % lower): 12,600-20,000 cells differ by more than 5 C (up to -62 C, 1-4 cells from the wells), and net produced heat is 9 % lower (case1 48.99 -> 44.62 PJ, case165 110.41 -> 100.00 PJ). Fault cells differ by up to 5.7 MPa in stress and up to 38 C. With the boundary more than 2 km away, this is numerical: either VOLMOD or the `*CONVERGE *MAXRES 1.0e-3` that comes with it. Test runs `case1_closed_maxres` / `case165_closed_maxres` (closed + MAXRES only) were added to separate the two.
- The closed boundary reproduces the original aquifer runs of good cases: net heat within 0.15 %; fault cells within 10 kPa pressure, 0.8 C, 0.23 MPa stress; largest differences elsewhere 3-4 MPa in a few cells next to wells (19 cells > 0.5 MPa in case1). The existing aquifer, connected at only 7 edge columns, makes almost no difference in cases that run.

Conclusion so far: VOLMOD x1e3 is not a constant-pressure boundary in this coupled model, it changes the near-well results by about 9 % in heat, and x1e4 is numerically unstable. The closed boundary is practically equivalent to the current aquifer for the cases that run, and lets case 79 run to 2060 (local run).

### Follow-up (2026-10-14)

- Aquifer exchange in all 190 usable param_clustering runs (from the 2060 material-balance report in each .out): water from the aquifer 2.3e4-6.6e5 m3 = 0.02-0.52 % of the injected water (median 0.09 %); enthalpy 0.02-0.73 % of the net produced heat (median 0.11 %). Inflow only in every run (`*AQLEAK` off: the aquifer never takes water).
- The direct cell-by-cell comparison of aquifer vs closed is for case1 and case165 only; extending it to all 190 runs rests on the small exchange above. Realization 193 (cases 79, 175) is the exception: there the aquifer pressurised the tight north tip.
- Larger multiplier: case79 well-block pressure change at about day 2185 (2035-12), the last step of the x1e4 run: PRO1 -116 (x1e3) / -179 (x1e4) / -1181 kPa (closed, local 2024.20 run); PRO3 -425 / -490 / -1307; INJ3 +793 / +769 / +1456. x1e4 gives the same pressure support as x1e3 (within about 65 kPa) and then fails. In this tight realization VOLMOD reduces producer drawdown by about 0.8-1.1 MPa against closed (the closed run is a different STARS version and machine).

## Final runs of cases 79 and 175, closed boundary (human decision 2026-10-14)

Checked 2026-10-14 in `param_clustering_dat_files/`:
- `case79.dat` / `case175.dat`: identical to template v7 (closed) filled with case-list rows 79 / 175, except that the aquifer lines are commented out instead of deleted (same effect). case79.dat also has the 2040 and 2050 output dates switched on. Realization 193 property files.
- Both runs: "Stopping end time reached" at 2060-01-01; `analyze`: finished normally, injection/production mismatch 0.52 % (79) / 0.77 % (175).
- sr3: no NUL blocks, all 5 grid properties and the well data readable; case79 4 grid times (2030/40/50/60), case175 2 (2030/60). md5: case79.sr3 cd9f4eb0231d36f117945ea0e1b517e7, case175.sr3 75e9a5965a590f8b826d927f6b747d3d.
- Both were run on SE3-TS2 (Windows) with STARS 2024.20; the other 190 cases ran on Sherlock with STARS 2025.20.
