"""post4_assemble_DGSA_params_responses.ipynb Steps 1-2 for DGSA_select_params3, as a script: the master
(Petrel 261027 + CMG seed 3369) and the DGSA table with NPV and the area-integrated dFST. The parameters are
DGSA_PARAMETERS without Zmin/Zmax, which ensemble 261027 does not sample. Writes the same files as the notebook:
processed/pre_parameter_sampling/261027_DGSA_select_params3_sampled_parameters_master.csv and
DGSA_select_params3_dat_files/0_DGSA_select_params3_DGSA_params_responses.csv."""
import sys
from pathlib import Path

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
responses = ('npv', 'dFST_area_faults', 'dFST_area_sum')

merge_petrel_and_sampled_parameters(petrel_parameters_path, cmg_sampled_parameters_path, master_path, allowed_not_complete='all')
master = pd.read_csv(master_path, keep_default_na=False, na_values=[''])
print(f"master {master_path.name}: {len(master)} realizations; Petrel RESULT {master['RESULT(string)'].value_counts().to_dict()}")

cases = pd.read_csv(F / f'0_{name_prefix}_case_list.csv')
assert set(master.PORO_file) == set(cases.PORO_file)
npv = pd.read_csv(F / f'0_{name_prefix}_npv_summary.csv')
ai = pd.read_csv(F / f'0_{name_prefix}_dFST_area_integral_summary.csv')
print(f"NPV: {npv.npv_usd.notna().sum()} of {len(npv)} cases; facility cost {npv['capex_facility_fixed_usd'].dropna().unique() / 1e6} MM$")
s = ai.dropna(subset=['dFST_area_integral_km2'])
print(f"area integral: {len(s)} of {len(ai)} cases; layers {s['k_range'].fillna('all').unique().tolist()}, noise floor {s['noise_floor'].unique().tolist()}")

wide = assemble_params_responses(cases, npv, None, master, area_integral_summary=ai)
response_cols = response_columns(wide, responses=list(responses))
dgsa = dgsa_table(wide, parameters=parameters, response_cols=response_cols)
out = F / f'0_{name_prefix}_DGSA_params_responses.csv'
dgsa.to_csv(out, index=False)
print(f"{len(dgsa)} parameter sets x {dgsa.shape[1]} columns ({len(parameters)} parameters) -> {out.name}")
for lay in sorted({c.rsplit('_L', 1)[1] for c in response_cols}):
    ok = complete_cases(dgsa, lay, response_cols)
    bad = dgsa.loc[~dgsa.param_id.isin(ok), ['param_id', f'note_L{lay}']].values.tolist()
    print(f"  layout {lay}: {len(ok)} complete; missing {bad}")
pairs = parameter_correlations(dgsa, list(parameters), threshold=0.15)
print(f"parameter pairs with |Spearman| >= 0.15: {len(pairs)}"); print(pairs.round(3).to_string(index=False) if len(pairs) else '')
