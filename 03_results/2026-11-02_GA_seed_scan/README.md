# GA batch: LHS seed and initial stress ratio at the fixed stress state (2026-11-02)

Request (human): a GA version of pre3 (`02_code/notebooks/pre3_generate_sim_files_Vienna_GA.ipynb`) that samples only
Poisson's ratio and the thermal expansion coefficient and fixes every other parameter at the base values of the human's
parameter table. P_mean and Temp_grad vary through realizations 742-841 (one porosity pattern rescaled;
`../2026-11-02_real742_841_extraction_check/`).

## Seed (`seed_scan_GA.py`, `.log`, `seed_scan_GA.csv`)
- As in the notebook: `qmc.LatinHypercube(d=2, seed).random(100)`, columns (THEXPCOEF, PR), row i paired with realization
  742 + i. P_mean ranks from the mean active porosity of the extracted files (a monotone function of P_mean in this
  batch), Temp_grad from TEMP. Seeds 1-20,000; criterion the largest |Spearman| over PR-THEXPCOEF and PR/THEXPCOEF x
  P_mean/Temp_grad.
- Typical seed: 0.15 (1st-99th percentile 0.05-0.31; one coefficient has a std of 0.10). Seed 3369 (params3): 0.18.
- **Seed 5253: 0.019** (PR-THEXPCOEF -0.008, PR-P_mean +0.019, PR-Temp_grad -0.002, THEXPCOEF-P_mean +0.006,
  THEXPCOEF-Temp_grad +0.009). Used in the notebook. P_mean vs Temp_grad is -0.18, fixed by the Petrel ensemble.
- The floor re-extraction changes the mean porosity by < 1e-6, so the ranks and the seed choice are not affected.

## Initial stress ratio at the fixed stress state (`corner_initial_fst.py`, `.log`)
Regression of the params3 2030 maximum FST on SH, Sh, Sv, SH_azi (quadratic) and PRES_init, 200 parameter sets:
R2 0.998 / 1.000, residual std 0.001 / 0.0004.

| | fault0 | fault1 |
|---|---|---|
| params3 maximum (the table's note) | 0.434 | 0.466 (set 182, SH_azi 167) |
| predicted at the GA base values (SH_azi 178) | 0.437 | 0.458 |
| predicted at the same gradients, SH_azi 160 | 0.403 | 0.471 |

- The base gradients are the conservative corner for both faults. The azimuth is not: 178 deg is the worst for fault0,
  but fault1's ratio is highest at 158-164 deg (0.471) and 0.013 lower at 178. fault1 is the fault that gains up to 0.17
  in operation (S01/S02), so a fault1-conservative case would use SH_azi about 160 deg (fault0 then 0.403).
- **Changed to 160 deg (2026-11-02, human).** Step 2 rerun: `GA_params_sampled_params_seed5253.csv` differs from the 178-deg
  version only in SH_azi and the stress columns derived from it (sampled and other fixed columns identical, asserted).
  Gradients x / y / xy -5.651 / -8.279 / +1.102 MPa/km, reference block 13,419.8 / 19,659.3 / 31,084.4 / -2,617.8 kPa.
- The GA runs' 2030 output gives the actual value (`max_FST_start` of the dFST summary).

## Notebook check (Step 2 run, Step 3 into the session scratchpad)
- `processed/pre_parameter_sampling/GA_params_sampled_params_seed5253.csv`: 100 rows, files 742-841 in order, PR
  0.202-0.399 and THEXPCOEF 6.04e-6-1.098e-5 with one value in each hundredth of the range, all fixed columns constant,
  reference-block stresses constant.
- Step 3 (4 layouts of `DGSA_select_params_to_simulate.csv` x 100 sets = 400 dat files, template v8), written to the
  scratchpad only: no placeholder left in any file. Reservoir rock in case1: ELASTMOD 32500000, POISSRATIO 0.2061,
  THEXPCOEF 9.97495e-06, ROCKCP 2710000, THCONR 265200, REFPRES 24500, STRESSGRAD3D -5.254 / -8.676 / -13.09 / 0.120 (178-deg test; at 160 deg -5.651 / -8.279 / -13.09 / 1.102).
  The over- and underburden keep the template values.
- Run Step 3 after the floor re-extraction (the dat files include the property files by name, so the order does not
  matter for the files, only for what the runs read).
