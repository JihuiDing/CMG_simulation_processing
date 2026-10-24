# DGSA_select_params: the 3 cases not usable after the Sherlock check (601, 783, 687)

Date: 2026-10-21. Data: `processed/pre_sim_dat_files/DGSA_select_params_dat_files/` (800 cases = 4 GA layouts S01-S04 x 200 parameter sets, realizations 242-441; STARS 2025.20 on Sherlock, no boundary aquifer). Check: `0_DGSA_select_params_sim_check_summary.csv` (Sherlock run, job 48831905): 797 of 800 usable, all 800 sr3 intact and readable.

Scripts in this folder: `wells_ts.py` (well time series of the failed and sibling cases from the sr3), `all_wells_summary.py` (per-case well summary of all 800 sr3), `real_props.py` (property statistics of the 200 realizations; needs the 2026-10-21 fix of `pre_CMG_format_decompress.py`).

## Facts

Failed cases (`failed_and_sibling_cases_overview.csv`, `well_time_series/`):
- case601 (S04, parameter set 1, realization 242): FATAL "Too many consecutive timestep cuts. Convergence not achieved" at 2044-10-06, step 106. The time steps before the failure were 47-112 days (no gradual collapse); wells calm: injectors at the 30 MPa maximum BHP from the start, PRO2 at the 10 MPa minimum, PRO1/PRO3 at 15-16 MPa, total rate about 2,600 m3/d (good cases: 10,000-30,000 m3/d).
- case783 (S04, set 183, realization 424): same FATAL at 2056-03-24, step 130; time steps were growing (89 to 262 days) when it failed; injectors at 30 MPa, PRO2 at 10-13.5 MPa, total rate about 2,200 m3/d.
- case687 (S04, set 87, realization 328): finished 2060, but cumulative injection 24.1 Mm3 vs production 20.4 Mm3 (mismatch 15.5 %). All three injectors at the 30 MPa maximum and all three producers at the 10 MPa minimum for the whole run (the only such case of the 800); INJ1 decays from 460 to 3 m3/d, INJ3 never injects.
- The .out of 601/783 reports end date 2030-01-01 because the FIELD summary is written only at the output dates (2030, 2060); the sr3 well time series run to the failure.
- The same three parameter sets ran to 2060 in layouts S01, S02 and S03 (cases 1/201/401, 87/287/487, 183/383/583), with mismatch < 1.3 %. The failures are specific to layout S04.
- Layout S04 has the S03 injectors (i,j) = (49,78), (54,87), (56,71) but its producers 30-45 cells to the north, (54,118), (62,124), (64,114). No fault lies between them (fault 1 is at j >= 147 for i 46-70, fault 0 at i 23-43).
- Well control (all dat files): `*VRI_GROUP 'PRO-GRP' *FROM 'INJ-GRP'` with `*GCONP *RECYCLE *WATER 1.0`: the producers are given the injectors' rate as target. When a producer reaches its 10 MPa minimum BHP it cannot deliver that rate, so production falls short of injection. The injection/production mismatch of the check therefore measures "producers pinned at the minimum BHP in a reservoir that cannot carry the injected water to them", not a numerical error.
- Over all 800 cases (`all_800_cases_well_summary.csv`): S04 has the lowest median cumulative production (195 Mm3; S01 304, S02 296, S03 240), 15 cases with at least one producer at the minimum BHP for > 90 % of the time (S01 10, S02 0, S03 0) and the only unfinished runs. Cumulative production per parameter set correlates strongly across layouts (Spearman 0.87-0.98), i.e. tight realizations are tight in every layout.
- The three failed cases are among the 15 least productive S04 cases (rank 5, 13 and 10 of 200). The other 12 ran to 2060 with mismatch < 1.6 %.
- Realizations 242, 328, 424 (`realization_property_stats.csv`): reservoir (layers 5-20) geometric-mean permeability 3.2 / 4.3 / 3.4 md (1st / 4th / 2nd percentile of the 200 realizations; median 88 md), mean porosity 0.066-0.069 (4th-6th percentile; median 0.099), 2,900-6,300 cells with porosity < 0.01 (98th-100th percentile; median 0). At the S04 producer columns the geometric-mean permeability is 0.8 / 0.4 / 2.5 md (percentiles 2 / 0 / 7; median 48 md); at the injector columns 17 / 59 / 12 md (median 169). S04 cumulative production correlates with the producer-column permeability (Spearman 0.90).
- The earlier failures of param_clustering (cases 79/175, realization 193) were also a tight realization (geomean 6.6 md, 2,058 cells < 0.01) but had a different mechanism (boundary aquifer, removed since).
- Side finding, fixed: `pre_CMG_format_decompress.CMG_format_decompress` dropped the exponent of run-length tokens such as `2*6.566e-05` (read as 6.566). It made the property files look as if 28 cells of realization 242 had porosity 1-6.6. The raw Petrel GSG porosity (max 0.174), the property file as STARS reads it (sr3 POROS 6.6e-5 at those cells) and the fixed reader agree; over the 200 realizations the maximum porosity is 0.25. The grid files used for the fault/coordinate arrays contain no such tokens, so earlier results from the decompressor (notebook `post1_extract_grid_coor_fault_id.ipynb`) are not affected; the QC script `qc_verify_extracted_properties.py` has its own correct reader.

## Interpretation (not proven)

- case687 is a physically meaningful result: in the tightest realization, the S04 producers 1.5-2 km from the injectors cannot be reached by the injected water within the 10-30 MPa well limits, so the field pressurises and production is 15 % below injection. Whether to use it depends on what the response is for: for DGSA sensitivities it is a valid (poor) outcome of layout S04 for that parameter set; the mismatch threshold of 5 % was set to catch runs that hit well constraints, which is what happened.
- case601 and case783 diverge suddenly, with calm wells and large time steps, in the two tightest realizations, with a producer at the minimum BHP for 15-25 years. The pressure drop of 20 MPa between injectors at 30 MPa and a producer at 10 MPa, across 0.4-0.8 md rock, together with the two-way geomechanical coupling (`*GCOUPLING 2`, porosity a function of pressure/stress, updated every 2 steps) in cells with porosity near zero is the most plausible setting for a Newton divergence, but the sr3 has no grid output after 2030, so the failing cells cannot be located.

## Diagnostic rerun (prepared, not run)

`processed/pre_sim_dat_files/DGSA_diagnostic_dat_files/case601_diag.dat`, `case783_diag.dat`: identical to the originals except grid output at extra dates before the failure (601: 2040, 2042, 2043, 2044-01/04/07/09; 783: 2040, 2050, 2054, 2055-01/07, 2056-01). Submit on Sherlock from that folder with `sbatch submit_diagnostic.sh`. With the output, check PRES/TEMP/POROS/stresses near the S04 producers and the near-zero-porosity cells at the last written date, as in the case 79 diagnosis.

## Options for the DGSA responses

1. Treat all three as "layout S04 fails for this parameter set" and exclude them (3 of 800; for DGSA with 200 sets per layout the loss is small, but the excluded sets are the tightest realizations, so the S04 sensitivities lose their worst cases).
2. Use case687 (finished, physical) and exclude only 601 and 783. Filling 601/783 with the response up to the failure date changes the meaning of the response and is not recommended.
3. Rerun 601 and 783 with numerical changes (smaller `*DTMAX`, `*GCUPDATE 1`, `*MAXRES`), after checking on 2 good cases that the results do not change (as proposed for 79/175).

Decision owner: human.
