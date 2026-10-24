# EMV/CAPEX and PES vs surface-facility cost, param_clustering (2026-10-20, Claude)

Check run of `02_code/notebooks/post2-1_EMV_PES_vs_facility_cost.ipynb` (`post_calculate_npv.py` v1.10). Input: `param_clustering_dat_files/0_param_clustering_npv_summary.csv` (192 cases = 2 layouts x 96 parameter sets, all with an NPV; v1.9 assumptions, facility 125 MM$, no flowline). Facility costs 50-250 MM$ in steps of 10 MM$. Not the official output, which the notebook writes to `param_clustering_dat_files/` when the human runs it.

Definitions (per layout, parameter sets equally weighted): EMV = mean NPV; EMV/CAPEX with CAPEX = CAPEX_wells + facility cost; PES = fraction of cases with NPV > 0.

Method: NPV(F) = NPV0 + F0 + OM_PV0 - F (1 + OM_PV0 / F0) (`npv_at_facility_cost`), exact for the model; full re-runs of `evaluate_folder` at 80 and 250 MM$ agree to within 1.5e-7 $ for all 192 cases.

Results (`0_param_clustering_emv_pes_vs_facility_cost.csv/.png`):

| | layout 1 | layout 2 |
|---|---|---|
| break-even facility cost (EMV = 0) | 110.8 MM$ | 120.3 MM$ |
| at 125 MM$ (summary): EMV, EMV/CAPEX, PES | -24.9 MM$, -0.144, 0.53 | -8.2 MM$, -0.047, 0.56 |
| at 50 MM$: EMV/CAPEX, PES | 1.08, 0.74 | 1.25, 0.72 |
| PES = 0 from | 230 MM$ | 250 MM$ |

EMV falls by 1.75 MM$ per MM$ of facility cost (1 for the CAPEX + 0.75 for the O&M PV, 6 %/yr x annuity factor 12.59). PES drops faster above about 120 MM$; the two layouts have similar PES below 120 MM$, and layout 2 keeps more profitable cases at higher costs.

## NPV CDF (notebook Step 3, added later on 2026-10-20)
`0_param_clustering_npv_cdf_facility_125MM.png` shows the empirical CDF of the NPV over the 96 parameter sets of each layout at 125 MM$ (`plot_npv_cdf`). Each curve marks its EMV; PES = 1 - CDF(0).
- Layout 1: EMV -24.9 MM$, PES 0.53.
- Layout 2: EMV -8.2 MM$, PES 0.56.
- The curves overlap below about -50 MM$. Layout 2 has a longer upper tail (maximum 208 vs 169 MM$).
