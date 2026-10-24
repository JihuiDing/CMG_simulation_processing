# Review of the well pressure limits in the Vienna dat files (DGSA_select_params)

Date: 2026-10-22. Script `bhp_check.py`; tables `well_pressures.csv`, `injector_stress_cooling.csv`. Limits in every dat file: injectors `*OPERATE *MAX *BHP 30000` and `*MAX *STW 10000`; producers `*OPERATE *MIN *BHP 10000` and `*MAX *STL 10000`; producers follow the injection rate (`*VRI_GROUP`, `*GCONP *RECYCLE`). No `*BHPDEPTH`, so the BHP applies at each well's first perforation (layer 5).

## Facts
- Depth of the BHP point 2,370-3,010 m. Initial pressure there (median PRES_init, 9.55 kPa/m) 23.3-29.4 MPa.
- The initial stresses are effective (reference values / reference depth 2,375 m = the sampled gradients). Total Shmin = effective Sh gradient x depth + pore pressure = 36-46 MPa at the injectors (35-45 MPa with the lowest sampled gradient and pressure).
- Injectors: 30 MPa is 8-16 MPa below the initial total Shmin. It allows an overpressure of only 0.6-5.7 MPa, different for every well because the limit is absolute: S03/S04 INJ3 (3,010 m) 0.6 MPa, S01/S02 INJ1 (2,479 m) 5.7 MPa.
- Injectors are at 30 MPa 47-60 % of the time on average; all three for > 90 % of the time in 74-81 of 200 cases per layout. The injection rate cap (3 x 10,000 m3/d) is reached at the P90 of every layout.
- Cooling at the injectors (6 cases): the injector columns cool from 76-113 C to 30 C; the minimum effective principal stress there falls from 13.8-17.1 MPa (2030) to 6.4-11.3 MPa (2060). Pore pressure there 26-33 MPa. Total minimum stress in the cooled blocks therefore about 33-44 MPa, still above 30 MPa (block scale; the wellbore wall cools more).
- Producers are at the 10 MPa minimum only 0-4 % of the time (15 S04 cases, 10 S01). In the productive cases their BHP is 20-28 MPa, near or above hydrostatic.
- At 10 MPa BHP the static fluid level would be 1.3-2.0 km below surface.
- The NPV has no pumping cost: OPEX = 0.2 MM$/well/yr fixed + 0.22 $/m3 water handling + facility O&M. Estimated pump power from the median BHP and rates (static water column, 60 % efficiency, no friction): 0.2-1.9 MW per case, mostly for injection (wellhead pressure 1-6 MPa at 30 MPa BHP).

## Assessment
- Max injector BHP 30 MPa: safe against fracturing, also after cooling at the block scale, but conservative, and inconsistent between wells: the same absolute value gives each well a different overpressure, so the limit depends on well depth and on the sampled initial pressure (why PRES_init ranks 4th in the DGSA; `03_results/2026-10-22_dgsa_initial_pressure/`). A depth-consistent limit would be a fixed overpressure above the initial pressure, or a fraction of the total Shmin at each well (e.g. 0.9 x Shmin = 32-41 MPa), checked against the cooled stress (about 33 MPa minimum at the shallowest injector).
- Min producer BHP 10 MPa: rarely active, so it hardly affects the results; where active it implies a pump set below 1.3-2 km in 100-150 C brine, deeper than usual ESP practice. A limit from a pump setting depth (e.g. fluid level not below about 1,000 m, BHP_min = 9.55 kPa/m x (z - 1,000 m) = 13-19 MPa) is more realistic, and degassing (CO2) at low pressure is not modelled.
- Rate caps 10,000 m3/d per well (116 L/s): at the high end of geothermal practice but plausible; they cap NPV in the best realizations.
- Economics: pumping power is missing from the NPV. At an assumed 0.15 $/kWh, 1.9 MW is about 2.5 MM$/yr, a PV of roughly 25-30 MM$ over 30 years, comparable to the mean NPV (37-57 MM$). Friction in the wells would add to it.

Decisions for the human: the injector limit rule (absolute 30 MPa vs overpressure or Shmin fraction), the producer limit, and adding pumping cost to the NPV.

## How to define the injector limit (2026-10-22; `injector_limit_protocol.csv`)

STARS options (manual 2024.20, `COMMON/Recurrent Data`):
- `*OPERATE *MAX *BHP` is an absolute pressure at the well's reference layer (first perforation, unless `*BHPDEPTH` gives another depth; `*BHPGRAD` sets the gradient used to move it). One value per `*OPERATE` block, but `*TARGET *BHP 'INJ1' 'INJ2' 'INJ3'` followed by one value per well sets per-well limits.
- `*OPERATE *MAX *DWN | *DWA | *DWB`: drawdown = wellbore pressure minus block pressure, also for injectors (reference layer, maximum over open layers "to avoid formation damage", or injectivity-weighted average). It limits the excess over the current block pressure, so it does not cap the absolute pressure as the reservoir pressurises; use it only together with a `*MAX *BHP`.
- `*OPERATE *WCUTBACK *PRS v1 v2 v3`: cuts the rate when a perforated block pressure exceeds v1 (injectors).

Practice:
- Dutch geothermal protocol (SodM/TNO 2013, as described in the Netherlands Journal of Geosciences): maximum injection pressure 13.5 MPa/km x depth, reduced by 0.1 MPa per degree of cooling beyond 40 C, a depth-based cap that limits caprock failure and thermal fracturing.
- Stress-based: below the minimum horizontal stress (fracture closure) with a margin, as in US EPA Class I guidance and SPE CO2-storage studies.

Applied to the BHP points of the injectors (median Temp_grad 0.030 C/m; low/high 0.025/0.035): 31.9-37.5 MPa (30.7-39.0 over the Temp_grad range), i.e. 7.6-8.1 MPa above the initial pressure at every well (now 0.6-5.7 MPa) and 0.82-0.84 x the initial total Shmin. Against the cooled stress at the block scale (total about 33-44 MPa in the 6 cases checked) it keeps a margin, smallest at the shallowest injector (about 1.5 MPa).

Recommendation: per-well `*MAX *BHP` = 13.5 kPa/m x top-perforation depth - 0.1 MPa x max(0, T_res - T_inj - 40 C), computed in the dat-file generator from each case's well depths and Temp_grad, written with `*TARGET *BHP`; check against 0.9 x total Shmin per well. Requires regenerating the dat files and rerunning.

## Proposed well section for DGSA case 1 (not applied; 2026-10-22)

Case 1: layout S01, realization 242, Temp_grad 0.03037 C/m, PRES_init 24,827.5 kPa. Values from the case's sr3 initial state at each well's top perforation (layer 5).

| well | depth (m) | p0 (kPa) | T0 (C) | limit (kPa) | note |
|---|---|---|---|---|---|
| INJ1 (66,110) | 2,479 | 24,657 | 86.3 | max 31,840 | +7.2 MPa, 0.83 x total Shmin (0.9 x = 34,725) |
| INJ2 (69,92) | 2,642 | 26,204 | 91.2 | max 33,540 | +7.3 MPa, 0.82 x total Shmin (0.9 x = 36,940) |
| INJ3 (73,80) | 2,818 | 27,884 | 96.6 | max 35,386 | +7.5 MPa, 0.81 x total Shmin (0.9 x = 39,343) |
| PRO1 (61,98) | 2,602 | 25,827 | 90.0 | min 17,220 | drawdown 8.6 MPa |
| PRO2 (62,119) | 2,410 | 23,993 | 84.2 | min 15,390 | drawdown 8.6 MPa |
| PRO3 (63,77) | 2,883 | 28,500 | 98.6 | min 19,887 | drawdown 8.6 MPa |

Injectors: 13.5 kPa/m x depth - 0.1 MPa x max(0, T0 - 30 C - 40 C). Producers: pump intake at 1,000 m (assumption), minimum intake pressure 2 MPa (assumption, against degassing and cavitation; set from the brine's gas content), hot-brine gradient 9.5 kPa/m, friction neglected: BHP_min = 2,000 + 9.5 x (depth - 1,000) kPa.

Control change: production-driven operation with full reinjection (`*WPRODGROUP 'INJ-GRP' *FROM 'PRO-GRP'`, `*GCONI 'INJ-GRP' *RECYCLE *WATER 1.0`) instead of producers following the injectors (`*VRI_GROUP 'PRO-GRP' *FROM 'INJ-GRP'`, `*GCONP 'PRO-GRP' *RECYCLE *WATER 1.0`). Per-well limits written with `*TARGET *BHP` after the last `*PERF`.

## Expected effect of the proposed settings (prediction, 2026-10-22; to be confirmed by a rerun)

From the existing 800 runs: a cap of 3 x 7,200 m3/d would bind in 40-60 % of the cases (S04-S01) and cut the field production volume by 14-21 %; injectors are now at 30 MPa 47-60 % of the time. The new cooling term varies the injection limit by about 2.8 MPa over the sampled Temp_grad range (1.1-3.9 MPa reduction at 2.8 km).
- P_mean stays dominant but saturates at the high end (rate cap); PRES_init loses most of its effect (headroom about 8 MPa instead of 0.6-5.7 MPa, and it now acts in opposite directions on the injection and production margins); Temp_grad gains a negative path through the injection limit, partly offsetting its energy effect; thermal parameters (HCAP, THCOND) may gain weight in rate-capped cases, where NPV depends on thermal breakthrough.
- dFST/dCFS: lower in S01/S02 (lower rates), higher in S03/S04 (more injection where the deep injectors were nearly blocked); with balanced reinjection the poroelastic part shrinks, so thermal parameters (THEXPCOEF, E) may matter more.
- Optimization: the absolute 30 MPa limit penalizes deep injector positions (0.6 MPa headroom at 3,010 m vs 5.7 MPa at 2,479 m), a model artifact the optimizer would exploit; the proposed limit gives 7.6-8.1 MPa at all depths. The per-well limits must be computed inside the GA's dat generation. The DGSA batch and the representative sets must be redone with the new settings.

## Variant without per-well values (2026-10-22)

With T0 = Temp_grad x z + 11 C, the injector rule is linear in depth wherever the cooling exceeds 40 C (z > 59 / Temp_grad, at most 2,360 m; all injector top perforations are >= 2,479 m):
limit (kPa) = (13.5 - 100 x Temp_grad) x z + 5,900. So `*OPERATE *MAX *BHP 5900` with `*BHPDEPTH <injectors> 0.` and `*BHPGRAD <injectors> (13.5 - 100 x Temp_grad)` gives exactly the per-well limits, with one number per case and no well depths (case 1: 10.463 kPa/m -> 31,840 / 33,540 / 35,386 kPa, identical to the per-well values). Producers: `*MIN *BHP 2000`, `*BHPDEPTH 1000.`, `*BHPGRAD 9.5`. BHPGRAD only converts between the reference depth and the first perforation; the head below it is still the wellbore fluid column. Drawback: the reported injector BHP is referred to the surface (add BHPGRAD x depth to get the pressure at the top perforation).

## Test of template v8 (human, 2026-10-22; local STARS 2024.20, case 1 to 2030-03-01)

v8: producers `*MIN *BHP 2000` with `*BHPDEPTH 1000.` / `*BHPGRAD 9.5`; injectors `*MAX *BHP 101.3` with `*BHPDEPTH 0.` / `*BHPGRAD 12.8` (no cooling term; 12.8 is within -1.3 to +2.6 MPa of the full rule over the Temp_grad range, best single fit 12.6 at the median, and below 0.9 x total Shmin at every injector).
- Test 1 (v8 as is): FATAL after 0.5 days, "Too many attempts to decrease pressure below lower limit of 50 kPa" (CHKLIM). Referred to 0 m, an injector's BHP = perforation pressure - 12.8 x depth is negative whenever it runs below its limit (INJ2 -5.3 MPa, INJ3 -6.4 MPa; both shut). The convention itself is confirmed: INJ1 at its limit had 31,835 kPa at layer 5 (= 101.3 + 12.8 x 2,479.2) and 1,987 kPa more at layer 20 (gravity head); PRO2 at 15,390 kPa (= 2,000 + 9.5 x 1,409.5).
- Test 2 (injector reference 2,500 m, `*MAX *BHP 32101.3` = 101.3 + 12.8 x 2,500, same limit at every perforation): normal termination, 0 errors. Top-perforation pressures equal the intended limits (31,835 / 33,916 / 36,173 kPa; PRO2 15,390). Total injection 10,560 m3/d at 59 days vs 5,140 in the original case 1 (INJ3 5,151 vs 1,776); cumulative injected 0.747 vs produced 0.772 million m3.
- Required template change: `*BHPDEPTH 'INJ1' 'INJ2' 'INJ3'` 2500. and `*OPERATE *MAX *BHP 32101.3`. Reported injector BHP is then the pressure referred to 2,500 m; use the sr3 layer WELLPRES for the real pressure.
