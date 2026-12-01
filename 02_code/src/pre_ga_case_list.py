"""
Case list of a GA (well-placement optimization) batch from the GA's to_simulate csv
(raw/to_simulate/to_simulate_<run>_<stage>_<generation>.csv, one row per simulation the GA asks for):
    case_id | layout_id | INJ<n>_I/_J, PRO<n>_I/_J (n = 1-3) | param_set_id | realization | CMG parameters
The GA gives the parameters (sampled and fixed, as in the sampled-parameter file of pre3_generate_sim_files_Vienna_GA);
this module adds what the dat template also needs:
- <prop>_file = <realization>_<prop>.dat (PORO, PERMX, TEMP), checked against the property folder;
- the initial stress columns (pre_parameter_sampling.stress_state_columns, the same formulas as the sampling);
- case = 1..n in the csv order (case<case>.dat), next to the GA's case_id so the results can be returned to the GA.
Checks (ValueError): required columns, unique case_id, one well set per layout_id, one realization and one parameter
row per param_set_id, well cells inside the grid and the six wells of a case on different cells, property files exist.
compare_with_sampled_params checks the parameters against a sampled-parameter file (same realization -> same values).
"""
from pathlib import Path

import numpy as np
import pandas as pd

from pre_parameter_sampling import STRESS_STATE_COLUMNS, stress_state_columns

WELLS = [f'{w}{n}_{a}' for w in ('INJ', 'PRO') for n in (1, 2, 3) for a in ('I', 'J')]
ID_COLUMNS = ['case_id', 'layout_id', 'param_set_id', 'realization']
STRESS_INPUTS = ['SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']


def _cells(df):
    """Per row: the six (i, j) well cells."""
    return [list(zip(r[0::2], r[1::2])) for r in df[WELLS].to_numpy().tolist()]


def ga_case_list(
    df_ga: pd.DataFrame,
    ref_block_top_depth: float,
    ref_block_bottom_depth: float,
    property_folder=None,
    property_list=('PORO', 'PERMX', 'TEMP'),
    grid_ni_nj=(139, 248),
) -> pd.DataFrame:
    """
    Case list for the dat files from a GA to_simulate table (see the module docstring).
    df_ga               : the to_simulate csv as read by pandas
    ref_block_*_depth   : top and bottom depth (m) of the initial-stress reference block
    property_folder     : folder of the property include files (data_properties); None skips the file check
    grid_ni_nj          : grid size in i and j (well cells must be 1..ni, 1..nj)
    Returns: case, the GA columns in their order, <prop>_file, STRESS_STATE_COLUMNS.
    """
    df = df_ga.copy()
    missing = [c for c in ID_COLUMNS + WELLS + STRESS_INPUTS if c not in df.columns]
    if missing:
        raise ValueError(f'GA table without the columns {missing}')
    if 'case' in df.columns:
        raise ValueError("GA table has a 'case' column; case is the dat-file number set here")
    if df[ID_COLUMNS].isna().any().any() or df[WELLS].isna().any().any():
        raise ValueError('empty case_id, layout_id, param_set_id, realization or well cell')

    dup = df.loc[df['case_id'].duplicated(keep=False), 'case_id'].unique().tolist()
    if dup:
        raise ValueError(f'case_id not unique: {dup[:10]}')

    # one well set per layout, one realization and parameter row per parameter set
    n_wells = df.groupby('layout_id')[WELLS].nunique().max(axis=1)
    if (n_wells > 1).any():
        raise ValueError(f'layouts with more than one well set: {n_wells[n_wells > 1].index.tolist()[:10]}')
    given_stress = [c for c in STRESS_STATE_COLUMNS if c in df.columns]
    param_cols = [c for c in df.columns if c not in ID_COLUMNS + WELLS + given_stress]
    file_cols = [f'{p}_file' for p in property_list]
    n_par = df.groupby('param_set_id')[['realization'] + [c for c in param_cols if c not in file_cols]].nunique(dropna=False).max(axis=1)
    if (n_par > 1).any():
        raise ValueError(f'parameter sets with more than one realization or parameter value: {n_par[n_par > 1].index.tolist()[:10]}')

    # well cells: integers inside the grid, six different cells per case
    w = df[WELLS]
    if not all(pd.api.types.is_integer_dtype(w[c]) for c in WELLS):
        raise ValueError(f'well cells not integers: {[c for c in WELLS if not pd.api.types.is_integer_dtype(w[c])]}')
    ni, nj = grid_ni_nj
    I, J = w[[c for c in WELLS if c.endswith('_I')]], w[[c for c in WELLS if c.endswith('_J')]]
    outside = df.loc[((I < 1) | (I > ni)).any(axis=1) | ((J < 1) | (J > nj)).any(axis=1), 'case_id'].tolist()
    if outside:
        raise ValueError(f'well cells outside the grid (1-{ni}, 1-{nj}): {outside[:10]}')
    shared = [cid for cid, cells in zip(df['case_id'], _cells(df)) if len(set(cells)) < 6]
    if shared:
        raise ValueError(f'two wells on the same cell: {shared[:10]}')

    # property files of the realization
    for p in property_list:
        name = df['realization'].astype(str) + f'_{p}.dat'
        if f'{p}_file' in df.columns and not (df[f'{p}_file'] == name).all():
            raise ValueError(f'{p}_file is not <realization>_{p}.dat')
        df[f'{p}_file'] = name
    if property_folder is not None:
        folder = Path(property_folder)
        absent = sorted({f for p in property_list for f in df[f'{p}_file'] if not (folder / f).is_file()})
        if absent:
            raise ValueError(f'property files not in {folder}: {absent[:10]}')

    # initial stress state; a GA table that has the columns must agree
    stress = stress_state_columns(df[STRESS_INPUTS], ref_block_top_depth, ref_block_bottom_depth)
    for c in given_stress:
        if not np.allclose(df[c], stress[c], rtol=1e-5, atol=1e-9):
            raise ValueError(f'{c} of the GA table differs from the stress state computed from the gradients and azimuth')
    df = df.drop(columns=given_stress)
    for c in STRESS_STATE_COLUMNS:
        df[c] = stress[c]
    df.insert(0, 'case', range(1, len(df) + 1))
    return df


def compare_with_sampled_params(case_list: pd.DataFrame, sampled_params: pd.DataFrame, rtol: float = 1e-5) -> pd.DataFrame:
    """
    Parameters of the case list vs a sampled-parameter file (row = realization, by PORO_file): every numeric column
    both have must agree (rtol: the files are written with 6 significant digits). Returns one row per difference
    (case_id, realization, column, case-list value, sampled value); realizations not in the file are listed with
    column '(realization not in the file)'. Empty: no difference.
    """
    ref = sampled_params.set_index('PORO_file')
    if ref.index.duplicated().any():
        raise ValueError('sampled-parameter file has a PORO_file twice')
    cols = [c for c in case_list.columns if c in ref.columns and c != 'PORO_file'
            and pd.api.types.is_numeric_dtype(case_list[c]) and pd.api.types.is_numeric_dtype(ref[c])]
    rows = []
    for _, r in case_list.iterrows():
        if r['PORO_file'] not in ref.index:
            rows.append({'case_id': r['case_id'], 'realization': r['realization'], 'column': '(realization not in the file)',
                         'case_list': np.nan, 'sampled': np.nan})
            continue
        s = ref.loc[r['PORO_file']]
        for c in cols:
            if not np.isclose(r[c], s[c], rtol=rtol, atol=1e-12):
                rows.append({'case_id': r['case_id'], 'realization': r['realization'], 'column': c, 'case_list': r[c], 'sampled': s[c]})
    return pd.DataFrame(rows, columns=['case_id', 'realization', 'column', 'case_list', 'sampled'])
