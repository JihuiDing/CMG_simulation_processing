# DGSA_select_params2: why 39 cases exceed the 5 % injection/production mismatch

Date: 2026-10-23. Check: `0_DGSA_select_params2_sim_check_summary.csv` (Sherlock job 49253611): 758 of 800 usable; 39 mismatch > 5 %, 3 not finished (S03 x2, S04 x1). Script `s04_mismatch.py`, table `s04_wells.csv` (well time series of all 200 S04 cases, after year 1).

## Facts
- All 39 mismatch cases are layout S04. Mismatch medians: S01-S04 0.0 %; 75th percentile S01 0.3, S02 0.2, S03 0.0, S04 4.5 %; max S04 30.6 % (S01 3.9, S02 1.1, S03 4.1).
- In the 39 cases all three producers are at their minimum BHP (2,000 kPa at 1,000 m) and all three injectors at their maximum (32,101.3 kPa at 2,500 m) for > 90 % of the time (37 of 39 have both for all six wells). Injection exceeds production in all 39 (median 7,570 vs 6,850 m3/d total).
- Their realizations are tight: median P_mean percentile 10 (max 56) among the S04 sets, vs 60 for the other S04 cases.
- The other 161 S04 cases mostly run at the rate cap: in 124 the injectors average the 10,000 m3/d cap (field 30,000 m3/d).
- Only 7 of the 39 have any well averaging more than 7,200 m3/d (13 more than 5,000).

## Interpretation
The mismatch is a well-control limit, not a numerical problem: the producers follow the injectors (`*VRI_GROUP`, `*GCONP *RECYCLE`), but in tight S04 realizations the new producer limit (pump at 1,000 m, 15-20 MPa at the perforations instead of 10 MPa) stops them before they reach the injection rate. With both ends at their pressure limits, injection and production are set independently by injectivity and productivity, and the producers deliver less.

A lower rate cap would not remove it: the mismatch cases run far below the cap; a cap of 7,200 m3/d per well would change mainly the 124 rate-capped cases (their NPV and dFST), not the 39.

## Options
1. Accept: the cases are physically consistent (net injection about 10 %, raising reservoir pressure); raise the post1 mismatch threshold for this batch or treat mismatch as a response.
2. Production-driven reinjection in addition to the current coupling (`*WPRODGROUP 'INJ-GRP' *FROM 'PRO-GRP'` + `*GCONI 'INJ-GRP' *RECYCLE *WATER 1.0`), so each group follows the other and the field runs at the smaller of the two capacities, as a real plant must. Untested in STARS (both targets lag one time step); test on 1-2 of these cases first.
3. Lower the producer limit (deeper pump or lower intake pressure), which moves the balance point but does not remove it.

## Test of option 2 (two-way recycling), 2026-10-23, local STARS 2024.20

`case687_recycle.dat` (this folder): case 687 (S04, the largest mismatch, 30.6 % at 2060) with `*WPRODGROUP 'INJ-GRP' *FROM 'PRO-GRP'` and `*GCONI 'INJ-GRP' *RECYCLE *WATER 1.0` added after the existing `*VRI_GROUP` / `*GCONP` lines; run to 2031-01-01.
- Original case 687 over its first year: injected 5.10 Mm3, produced 0.63 Mm3 (mismatch 112 %); every well at its pressure limit.
- With two-way recycling: injected 0.398 Mm3, produced 0.396 Mm3 (mismatch 0.6 %). Producers at their 2,000 kPa minimum (the binding side), injectors on the group rate target at 23.4-24.3 MPa BHP, well below their limit. Rates decline smoothly (2,430 -> 1,057 m3/d field total), no oscillation, 0 errors, no constraint-switching messages.
- The field now runs at the producers' capacity: about 1,060 m3/d instead of the 6,000-14,000 m3/d of the original, i.e. this tight S04 case produces about 6 times less heat. That is the physically consistent result of full reinjection.

Spiral check on a normal case (`case1_recycle.dat`, S01, 59 days): with two-way recycling the field rates (22,300 -> 11,150 m3/d) and well BHPs follow the one-way v8 run closely (one-way at day 59: 10,560 injected / 10,930 produced; two-way 11,150 / 11,610); injectors at their limits, PRO2 at its minimum, no oscillation, no ratcheting down, 0 errors. Cumulative mismatch 3.2 % (the injectors are the binding side here, as in the one-way run).

Conclusion: adding `*WPRODGROUP 'INJ-GRP' *FROM 'PRO-GRP'` + `*GCONI 'INJ-GRP' *RECYCLE *WATER 1.0` to the existing coupling makes the field run at the smaller of the two capacities, removes the S04 mismatch, and leaves normal cases essentially unchanged. Adopting it means template v9 and a rerun of the batch (the 39 tight S04 cases will then produce far less: about 1,060 m3/d in case 687).
