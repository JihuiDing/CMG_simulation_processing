# 2026-10-14 delta CFS on the faults, from the sr3 (param_clustering)

Request (human): change in Coulomb failure stress for each fault cell and simulation, read directly from the sr3; the maximum per fault per simulation is the second objective of the well-placement optimization.

## Method

- Code: `02_code/src/post_delta_cfs.py` (md5 `278301fafc4d389a311d53a216a032b8` after the start_date option; the run above used `6b8be7232ac82385b5c15c41cc315f77`), notebook `02_code/notebooks/post3-5_delta_CFS_from_sr3.ipynb` (md5 `73b3ad7250a024c051edd5cc986272d9`; the run above used `5b7efe65781d5e6312d952ba10564665`), tests `02_code/tests/test_post_delta_cfs.py`, checks `02_code/scripts/qc_verify_delta_cfs.py`.
- For every fault cell (`JD_geothermal_coor&fault&dip.npy`: fault 0 = 6,394 cells, fault 1 = 10,028 cells, all 23 layers; 6 fault-1 cells are inactive in the runs and left out) and every grid time, the effective stress tensor is rebuilt from the sr3: S = s_max v_max v_maxᵀ + s_int v_int v_intᵀ + s_min v_min v_minᵀ (STRESMXP, STRESINT, STRESMNP; v from MXSTRDIR*, MNSTRDIR*; v_int = v_max × v_min).
- The tensor is resolved on the cell's own fault plane (upward normal from the per-cell dip and dip azimuth): sigma_n' = n·S n, shear traction tau = S n − sigma_n' n.
- delta CFS = delta tau − mu delta sigma_n', relative to the first grid output (2030-01-01), mu = 0.6 (as in the FSA notebooks). delta tau is taken along the initial shear direction on the plane (`shear='slip_direction'`); `'magnitude'` (change of |tau|) gives the same maxima to within 0.001 MPa on the cases checked. CMG stresses are effective (+ compressive), so delta sigma_n' includes the pore-pressure change. Positive = towards failure.
- Per case and fault: the maximum over the fault cells at each grid time after 2030, then over the times up to 2060-01-01.

Choices made by Claude, for the human to confirm (00_project/DECISIONS.md): slip-direction delta tau, mu = 0.6, reference time = first grid output, all layers (1-23) of the fault cells, maximum (not a percentile) as the objective.

## Checks (`qc_verify_delta_cfs_output.txt`, cases 1, 165, 62, 175)

1. **Frame of the direction vectors: x = east, y = north, z = up.** At t0 the maximum principal stress is vertical (median |MX_z| = 1.0000) and the minimum one horizontal at azimuth SH_azi + 90 (clockwise from +y), for every SH_azi checked (69.32, 68.62, 81.00, 84.47 deg = expected). x increases with i and y with j in the coordinate npy (UTM).
2. **Sign of z.** After cooling, MX tilts towards the injectors above the reservoir (median (MX_h·MX_z) −0.017 to −0.103 in layers 2-4 within 400 m of an injector) and away from them below it (+0.012 to +0.067 in layers 21-22); zero at t0. This is what thermal contraction gives in a z-up frame (the cooled zone pulls the rock around it inwards: radial stress becomes more tensile, tangential more compressive, as for a contracting Eshelby inclusion); z-down would give the opposite signs.
   - Follow-up (2026-10-14): the signal holds separately in x (cells east/west of an injector: −0.074 / −0.080 above, +0.047 / +0.060 below; cases 1 / 165) and in y (north/south: −0.113 / −0.111 above, +0.072 / +0.057 below), so x and y are each tied to z the same way. At the injectors the change is thermal: ΔT −42 / −76 C against ΔP +0.7 MPa, i.e. thermal strain (~5e-4) more than 10x the poroelastic one (~3.5e-5), so the pressure rise (an expansion, opposite sign) does not drive the tilt. Near the producers the signal is too small to use (|median| < 0.03).
   - The STARS manual does not state the frame of PRMXDIR/PRMNDIR, so z-up is inferred from this physics, not documented. **It matters**: with z flipped, the per-fault maxima change by −60 % to +200 % (e.g. case165 fault 1: 1.36 vs 0.86 MPa). Writing `STRESI ... STRESSHJK` in a test run would only check consistency between two CMG outputs whose frames are both undocumented; a controlled check would be a small STARS model with a single cooled (or heated) block, where the tilt sign is known (STARS 2024.20 is installed on this computer).
   - The `.geo` echo of the initial stress shows Shear (X-Y) = +2517.3 kPa and gradient −1.0601 kPa/m, against −2517.32 and +1.06007 in the dat file: CMG's internal xy sign differs from the input. The outputs are nevertheless in the frame above (point 1: the minimum principal stress is at the intended SH_azi + 90 in east/north coordinates).
3. **t0 against the existing FSA.** sigma_n' and |tau| at t0 equal `post_fault_slip_analysis.FSA_stress_based_per_cell` (SH = STRESINT, Sh = STRESMNP, Sv = STRESMXP, SH_azi from the case list, strike = dip azimuth − 90) to within 0.05 kPa (float32), on stresses of 7.5-25 MPa. So the azimuth, strike and normal conventions agree with the earlier FSA work.
4. **Dip and dip azimuth columns** (independent of the earlier FSA code): the fault 0 cell centres fit a plane dipping 38.0° towards 110° (columns: 38.4°, 108°). Fault 1 is curved (a single plane fits poorly), but its cells move about 180 m east per 185 m of depth between layers 5 and 20, i.e. about 45° dip to the east (columns: 43.8°, 80.5°). So column 5 is the down-dip azimuth, clockwise from north.
5. Signs that do not matter: of the principal direction vectors (unit test with flipped eigenvectors) and of the fault normal (unit test n vs −n).
6. Unit tests: tensor rebuild from eigenvectors with arbitrary signs; resolved stresses against `StressTransform3D_per_cell`; a pore-pressure rise of 1 MPa gives delta CFS = +0.6 MPa; a deviatoric scaling gives delta tau = 0.1 tau0; a shear change perpendicular to the slip direction gives 0 (slip-direction) vs |tau| change (magnitude); tables, end date, skipped cases, start date. All 47 tests pass.

## start_date option (2026-10-14, human request)

`start_date` (notebook Step 0; `delta_cfs_case(start_date=...)`): reference date of delta CFS and of the slip direction, a grid-output date 'YYYY-MM-DD'. Default `None` = the first grid output, the start of the run. A case without that grid date, or with it as its last grid date, gets no value (`dcfs_note`). Per-case tables and the summary have a `start_date` column. Existing per-case tables are reused only if their `start_date` matches.
- Rerun with the default (fresh folder): all values identical to the run above; 192 cases with start date 2030-01-01.
- Run with `start_date = '2040-01-01'` on a copy of those tables: case79 (the only case with 2040 output) recomputed, fault 1 max 0.093 MPa for 2040-2060 (0.225 for 2030-2060); the other 191 cases get "start_date 2040-01-01 is not a grid-output date". Most param_clustering runs write grid output at 2030 and 2060 only, so other start dates need runs with more output dates.

## Run

The notebook was executed end to end (save folder redirected to a local scratch folder; 192 cases; 163 s). All 192 cases are usable in the check summary regenerated on 2026-10-14 15:42 (see the note on cases 79 and 175 below).

Files:
- `0_param_clustering_dCFS_summary.csv`: one row per case (case-list columns, then `fault<f>_max_dCFS_MPa`, `fault<f>_date`, `fault<f>_ijk` (1-based), `max_dCFS_MPa`, `dcfs_note`)
- `0_param_clustering_dCFS/case<N>_dCFS.csv`: per case, one row per fault and grid time after 2030
- `qc_verify_delta_cfs_output.txt`: output of the check script

## Results

| | fault 0 | fault 1 |
|---|---|---|
| max delta CFS, min / median / max (MPa) | 0.025 / 0.096 / 0.348 | 0.125 / 0.721 / 2.865 |
| median, layout 1 / layout 2 (MPa) | 0.123 / 0.080 | 0.594 / 0.823 |
| layer of the maximum: 1-4 / 5-20 / 21-23 (cases) | 88 / 12 / 92 | 84 / 91 / 17 |

- Fault 1 has the larger maximum in all 192 cases, so `max_dCFS_MPa` is fault 1's value. 118 cases exceed 0.5 MPa and 76 exceed 1 MPa (all exceed 0.1 MPa, a commonly used triggering threshold).
- Largest: case77 (layout 1, 2.87 MPa at cell 90-74-5), case56, case97 (layout 2, 79-108-10).
- Same parameter set in the two layouts: Spearman 0.86 across parameter sets; layout 2 is larger in 59 of 96 (median +0.09 MPa).
- **NPV and max delta CFS are strongly correlated** (Spearman 0.86, 190 cases with an NPV from `03_results/2026-10-14_npv_vienna_assumptions/`): cases that extract more heat cool more rock and load the faults more. So the two objectives do conflict, as a Pareto search needs.
- Single-parameter Spearman correlations with max delta CFS are weak (|rho| ≤ 0.14; PR, FTM1, THEXPCOEF), so the realization (geology) or combinations matter more. Not analysed further.

## Notes and open points

- **Where the maximum is.** For fault 0 the maximum is in the overburden (layer 2) or underburden (22-23) in 180 of 192 cases. For fault 1 it is in layer 3 in 84 cases. Cells next to the top and bottom of the geomechanics grid (layers 1-2, 22-23) may be affected by the boundary conditions (bottom fixed in the normal direction). Whether those fault cells should count is the human's choice: `k_range = (5, 20)` restricts to the reservoir (case1: fault 0 0.109 → 0.063 MPa; case62: 0.071 → 0.024 MPa).
- **Cases 79 and 175 were rerun without the boundary aquifer** (case175.dat against case175.dat.bak: the 4 `*AQUIFER` lines commented out; case79.dat the same, with grid output also at 2040 and 2050). The other 190 cases still have the aquifer. They are evaluated here like the others; their values (79: 0.225, 175: 0.261 MPa) come from a different boundary condition. `case79.dat.bak` (the original) no longer exists; `pre_make_boundary_test_dats.py` used it and now falls back to the edited `case79.dat`.
- Only two grid times (2030, 2060) in most cases, so the maximum is at 2060; case79 has 2040 and 2050 too.
- The official output (`param_clustering_dat_files/0_param_clustering_dCFS_summary.csv` and `0_param_clustering_dCFS/`) has not been written; run the notebook to produce it.
