"""post4_assemble_DGSA_params_responses.ipynb Steps 1-2 for DGSA_select_params3 with the FST responses added
(2026-10-30): responses npv, dFST_area_faults, dFST_area_sum, FST_faults (max FST per fault, all cells, layers 2-22,
2030/2060) and FST_p99_faults (area-weighted 99th percentile). Same as
../2026-10-28_dgsa_params3_stacked_block_permutation/assemble_params3.py plus the dFST summary; rewrites
DGSA_select_params3_dat_files/0_DGSA_select_params3_DGSA_params_responses.csv (the earlier columns are unchanged)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from post_dgsa_inputs import DGSA_PARAMETERS, complete_cases, dgsa_table, parameter_correlations  # noqa: E402
from post_representative_sets import assemble_params_responses, response_columns                  # noqa: E402
from pre_parameter_sampling import merge_petrel_and_sampled_parameters                            # noqa: E402

G = root / '01_data' / 'geothermal_Vienna'
name_prefix, random_seed = 'DGSA_select_params3', 3369
F = G / 'processed' / 'pre_sim_dat_files' / f'{name_prefix}_dat_files'
petrel_parameters_path = G / 'raw' / 'from_Petrel' / '261027_realization_sampled_parameters.csv'
cmg_sampled_parameters_path = G / 'processed' / 'pre_parameter_sampling' / f'{name_prefix}_sampled_params_seed{random_seed}.csv'
master_path = G / 'processed' / 'pre_parameter_sampling' / f'261027_{name_prefix}_sampled_parameters_master.csv'
parameters = tuple(p for p in DGSA_PARAMETERS if p not in ('Zmin', 'Zmax'))
responses = ('npv', 'dFST_area_faults', 'dFST_area_sum', 'FST_faults', 'FST_p99_faults')

merge_petrel_and_sampled_parameters(petrel_parameters_path, cmg_sampled_parameters_path, master_path, allowed_not_complete='all')
master = pd.read_csv(master_path, keep_default_na=False, na_values=[''])
print(f"master {master_path.name}: {len(master)} realizations")

cases = pd.read_csv(F / f'0_{name_prefix}_case_list.csv')
assert set(master.PORO_file) == set(cases.PORO_file)
npv = pd.read_csv(F / f'0_{name_prefix}_npv_summary.csv')
ai = pd.read_csv(F / f'0_{name_prefix}_dFST_area_integral_summary.csv')
fst = pd.read_csv(F / f'0_{name_prefix}_dFST_summary.csv', keep_default_na=False, na_values=[''])
print(f"NPV: {npv.npv_usd.notna().sum()} of {len(npv)} cases; area integral: {ai.dFST_area_integral_km2.notna().sum()}; "
      f"dFST summary: {fst.max_FST.notna().sum()} (layers {fst.k_range.unique().tolist()}, {fst.start_date.unique().tolist()} -> {fst.end_date_used.unique().tolist()})")

out = F / f'0_{name_prefix}_DGSA_params_responses.csv'
old = pd.read_csv(out)
wide = assemble_params_responses(cases, npv, None, master, fst_summary=fst, area_integral_summary=ai)
response_cols = response_columns(wide, responses=list(responses))
dgsa = dgsa_table(wide, parameters=parameters, response_cols=response_cols)
# the earlier table is contained unchanged
shared = [c for c in old.columns if c in dgsa.columns and not c.startswith('note_')]
assert shared == [c for c in old.columns if not c.startswith('note_')], 'earlier columns missing'
num = old[shared].select_dtypes('number').columns
assert np.allclose(old[num].to_numpy(float), dgsa[num].to_numpy(float), equal_nan=True) and (old[shared].drop(columns=num).astype(str).to_numpy() == dgsa[shared].drop(columns=num).astype(str).to_numpy()).all(), 'earlier columns changed'
dgsa.to_csv(out, index=False)
print(f"{len(dgsa)} parameter sets x {dgsa.shape[1]} columns ({len(parameters)} parameters, {len(response_cols)} responses) -> {out.name}; "
      f"the {len(shared)} earlier columns unchanged")
print('responses:', sorted({c.rsplit('_L', 1)[0] for c in response_cols}))
for lay in sorted({c.rsplit('_L', 1)[1] for c in response_cols}):
    ok = complete_cases(dgsa, lay, response_cols)
    print(f"  layout {lay}: {len(ok)} complete; FST_fault0 {dgsa[f'FST_fault0_L{lay}'].min():.3f}-{dgsa[f'FST_fault0_L{lay}'].max():.3f}, "
          f"FST_fault1 {dgsa[f'FST_fault1_L{lay}'].min():.3f}-{dgsa[f'FST_fault1_L{lay}'].max():.3f}")
pairs = parameter_correlations(dgsa, list(parameters), threshold=0.15)
print(f"parameter pairs with |Spearman| >= 0.15: {len(pairs)}")
