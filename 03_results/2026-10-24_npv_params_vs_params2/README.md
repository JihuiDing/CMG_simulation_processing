# NPV of DGSA_select_params vs DGSA_select_params2

Date: 2026-10-24. Script `npv_batch_compare.py`; tables `npv_by_layout_old_vs_new.csv`, `npv_paired_old_vs_new.csv` (paired by layout and parameter set); `params2_npv_step5.png` (Step 5 of post2_calculate_npv after the fix).

Old: DGSA_select_params (LHS seed 11, template v7: injectors max 30 MPa, producers min 10 MPa, producers follow injectors). New: DGSA_select_params2 (seed 968, template v8: injectors 101.3 kPa + 12.8 kPa/m x depth, producers 2 MPa at 1,000 m, two-way recycling). Same 200 realizations with the same param_id, same layouts, same 90 MM$ facility cost, same economics.

## Facts
| layout | mean NPV old -> new (MM$) | positive old -> new | field at the rate cap old -> new | median paired change (MM$) |
|---|---|---|---|---|
| S01 | 45 -> 83 | 67 -> 80 % | 47 -> 57 % | +16 |
| S02 | 58 -> 100 | 66 -> 80 % | 46 -> 56 % | +20 |
| S03 | 37 -> 136 | 61 -> 94 % | 30 -> 78 % | +85 |
| S04 | -20 -> 30 | 44 -> 65 % | 21 -> 56 % | +32 |
(rate cap = produced volume above 97 % of 3 x 10,000 m3/d for 30 years)
- Cases that were at the rate cap in the old run: NPV change about 0 (median -1.4 to -0.1 MM$ per layout). Cases that were pressure-limited: +58 to +147 MM$ (median).
- NPV change follows the energy change (Spearman 0.998, about 4.2 MM$ per PJ). The energy change does not follow the resampled CMG parameters (|Spearman| <= 0.03 for KVKH, FTM0, FTM1), except the initial pressure (-0.22).
- CAPEX identical (same wells).

## Interpretation
The NPV rose because of the new injection limit, not the new seed: wells that were pressure-limited under 30 MPa now inject more (7-8 MPa headroom instead of 0.6-5.7 MPa), produce more energy and reach the rate cap more often; wells already at the cap are unchanged. S03 gains most because its injectors are the deepest (0.6-1.8 MPa headroom before). Two-way recycling and the higher producer limit lower production only in the tight realizations (e.g. case 687), which is small next to the gain.

## Transient sr3 read errors and the NPV
The NPV step reads only the small well and special-history time series of each sr3 (not the 60 MB of grid data), retries a failed read (`extract_case_checked`), and rejects a profile that does not reach the last 1 January of the run or whose time axis is not strictly increasing (added 2026-10-21 after cases 121 and 566 of the first batch had been written as single 2030 rows). All 797 params2 profiles have 31 rows to 2060-01-01. Step 3 computes the NPV from these csv profiles, not from the sr3.
