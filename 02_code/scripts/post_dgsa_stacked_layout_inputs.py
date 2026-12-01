"""DGSA input files with the well layout as a parameter: every simulation is one row.

Stacks the per-layout columns of 0_<prefix>_DGSA_params_responses.csv (post4) into one row per
case, in case order (0_<prefix>_case_list.csv), and writes the two files the DGSA package reads
(raw/DGSA-main: every column of the parameter file is a parameter, row n of the responses
belongs to row n of the parameters):

    0_<prefix>_DGSA_stacked_parameters.csv : the sampled parameters + layout (1-4 = S01-S04)
    0_<prefix>_DGSA_stacked_responses.csv  : npv_MMusd, dFST_area_sum_km2

Cases that did not finish normally keep their row; their responses are left empty, so drop
those rows from both files before clustering (the package does not accept NaN).

Usage (Anaconda python, from the repo root):
    python 02_code/scripts/post_dgsa_stacked_layout_inputs.py [prefix]   (default: DGSA_select_params2)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

project_root = Path(__file__).resolve().parents[2]
prefix = sys.argv[1] if len(sys.argv) > 1 else 'DGSA_select_params2'
folder = project_root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files' / f'{prefix}_dat_files'
responses = ['npv_MMusd', 'dFST_area_sum_km2']

wide = pd.read_csv(folder / f'0_{prefix}_DGSA_params_responses.csv')
cases = pd.read_csv(folder / f'0_{prefix}_case_list.csv', usecols=['case', 'layout_id', 'param_id'])
layouts = sorted(cases['layout_id'].unique())
params = [c for c in wide.columns if c != 'param_id' and '_L' not in c and not c.startswith('note')]

rows = cases.merge(wide[['param_id'] + params], on='param_id', how='left', validate='many_to_one')
if rows[params].isna().any().any():
    raise ValueError('some cases have no parameter set in the DGSA table')
for r in responses:
    rows[r] = np.nan
    for L in layouts:
        sel = rows['layout_id'] == L
        rows.loc[sel, r] = rows.loc[sel, 'param_id'].map(wide.set_index('param_id')[f'{r}_L{L}']).values
rows = rows.sort_values('case').reset_index(drop=True)
rows['layout'] = rows['layout_id'].map({L: n + 1 for n, L in enumerate(layouts)})

rows[params + ['layout']].to_csv(folder / f'0_{prefix}_DGSA_stacked_parameters.csv', index=False)
rows[responses].to_csv(folder / f'0_{prefix}_DGSA_stacked_responses.csv', index=False)
empty = rows[rows[responses].isna().any(axis=1)]
print(f"{len(rows)} cases x {len(params) + 1} parameters ({len(params)} sampled + layout, "
      f"{', '.join(f'{n + 1} = {L}' for n, L in enumerate(layouts))}); responses {responses}")
print(f"empty responses (not finished normally): {len(empty)} cases: "
      + ', '.join(f"case {c} ({L}, param_id {p})" for c, L, p in empty[['case', 'layout_id', 'param_id']].values))
print(f"written to {folder}")
