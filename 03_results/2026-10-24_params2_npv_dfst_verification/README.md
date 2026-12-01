# Verification of the NPV and dFST of DGSA_select_params2

Date: 2026-10-24. Script `verify_npv_dfst.py`: own implementations (h5py, numpy), not the project functions. Tables `profile_vs_sr3.csv`, `npv_recomputed.csv`, `dfst_recomputed.csv`.

## Checks and results
1. NPV and dFST have values exactly for the 797 usable cases of the check summary (317, 601, 746 have none).
2. Energy/water profiles vs the raw sr3 (14 cases incl. 687 and 2): cumulative energy (SPECIAL HISTORY 'ENERGY Cum', J -> PJ = 1e-15) and produced water (WELLS WATVOLSC) interpolated to each 1 January: max relative difference 3e-7 (produced energy), 2e-6 (injected energy), 4e-9 (water).
3. NPV recomputed from the profiles for all 797 cases (heat price 0.04 $/kWh on net energy, 6 wells x 0.2 MM$/yr, 0.22 $/m3 produced water, 6 %/yr of 90 MM$ facility O&M, discount 6.86 % on t = 1..30, CAPEX 2,500 $/m x well length + 90 MM$): max difference 0.000 $; CAPEX formula holds; one well length per layout (18.42 / 19.48 / 20.42 / 20.14 km for S01-S04).
4. dFST csv: settings start 2030-01-01, end 2060-01-01, all layers, for every case; no negative maximum dFST; no tensile cells.
5. dFST recomputed from the raw sr3 for 6 random cases (principal stresses and directions -> tensor -> per-cell fault plane -> |tau| / sigma_n'): max difference 5e-7 in dFST and FST, the same cell of the maximum in every case and fault.

## Note
- Largest stress ratio: case 288 (S02, param 88), fault 1 cell 77-112-14 (reservoir layer 14), 0.326 in 2030 -> 0.597 in 2060 (dFST 0.27), just below the 0.6 constraint. Next largest 0.480. In the previous batch the maximum was 0.534 (S02). Worth a look (local effect of the higher injection limit near fault 1?).
