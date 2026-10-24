"""
Change of the fault stress ratio (FST) on the fault cells, read directly from the sr3.

    FST = |tau| / sigma_n'        (shear-stress magnitude over effective normal stress on the
                                   cell's own fault plane; no cohesion, as in the FSA notebooks
                                   and 03_results/2026-10-16_fault_stress_ratio/)
    dFST(t) = FST(t) - FST(start)

The stress tensors are rebuilt exactly as for delta CFS (`post_delta_cfs.read_fault_stress`:
effective principal stresses and directions from the sr3, per-cell fault planes from
`JD_geothermal_coor&fault&dip.npy`). Slip is expected where FST reaches the friction
coefficient; the NSGA-II constraint is FST <= 0.6.

Output: ONE csv with one row per case (`fst_case_row`, `summarize_fst`), per fault
  fault<f>_max_dFST                largest increase of a cell over the grid times after the start
                                   date up to the end date
  fault<f>_dFST_date, _dFST_ijk    date and cell (i-j-k, 1-based) of that increase
  fault<f>_FST_start_at_max, fault<f>_FST_at_max   the ratio of that cell at the start and then
  fault<f>_max_FST, _FST_date, _FST_ijk   largest ratio of any cell at any of those times
  (the start included), for the constraint
then max_dFST and max_FST over the faults, the dates used, cell counts and `fst_note`.
"""

from pathlib import Path

import numpy as np
import pandas as pd

from post_delta_cfs import read_fault_stress, resolve_on_plane, start_index

FST_SETTING_COLUMNS = ('start_date', 'end_date_used', 'k_range')


def fault_stress_ratio(S, normals):
    """
    FST = |tau| / sigma_n' of every cell and time. S (n_cells, n_times, 3, 3) effective stress
    (compression positive), normals (n_cells, 3). Cells with sigma_n' <= 0 (tensile) get NaN.
    Returns (fst, sigma_n, tau), each (n_cells, n_times), stresses in the units of S.
    """
    sigma_n, tau_vec = resolve_on_plane(S, normals)
    tau = np.linalg.norm(tau_vec, axis=-1)
    with np.errstate(divide='ignore', invalid='ignore'):
        fst = np.where(sigma_n > 0, tau / sigma_n, np.nan)
    return fst, sigma_n, tau


def _times_used(dates, start_date, end_date):
    """Start index and the time indices from the start up to end_date (inclusive)."""
    r = start_index(dates, start_date)
    if end_date is not None:
        if end_date not in dates:
            raise ValueError(f"end_date {end_date} is not a grid-output date "
                             f"(last grid output {dates[-1]}); the run may not reach it")
        last = dates.index(end_date)
        if last <= r:
            raise ValueError(f"end_date {end_date} is not after the start date {dates[r]}")
    else:
        last = len(dates) - 1
    return r, list(range(r, last + 1))


def fst_case_row(sr3_path, cells, start_date=None, end_date=None, k_range=None,
                 n_retries=2, copy_local_first=False):
    """
    One summary row (dict) for one case: per fault the maximum dFST relative to `start_date`
    (None = first grid output) over the grid times up to `end_date` (None = all), its cell and
    date, the cell's FST at the start and then, and the maximum FST of any cell (start included).
    `cells` from post_delta_cfs.load_fault_cells; `k_range` is only recorded.
    """
    S, active, dates = read_fault_stress(sr3_path, cells, n_retries=n_retries,
                                         copy_local_first=copy_local_first)
    r, used_t = _times_used(dates, start_date, end_date)
    used = cells[active].reset_index(drop=True)
    fst, _, _ = fault_stress_ratio(S, used[['nx', 'ny', 'nz']].to_numpy())
    ijk = (used['i'] + 1).astype(str) + '-' + (used['j'] + 1).astype(str) + '-' + (used['k'] + 1).astype(str)
    row = {'start_date': dates[r], 'end_date_used': dates[used_t[-1]],
           'k_range': '' if k_range is None else f'{k_range[0]}-{k_range[1]}'}
    max_d, max_f = [], []
    for fid in sorted(cells['fault_id'].unique()):
        m = (used['fault_id'] == fid).to_numpy()
        f = fst[m][:, used_t]                      # (cells of the fault, times used)
        d = f - f[:, :1]
        later = d[:, 1:]
        if not np.isfinite(later).any():
            raise ValueError(f"fault {fid}: no finite stress ratio")
        c, t = np.unravel_index(np.nanargmax(later), later.shape)
        cf, tf = np.unravel_index(np.nanargmax(f), f.shape)
        sub_ijk = ijk[m].to_numpy()
        p = f'fault{fid}_'
        row.update({
            p + 'max_dFST': later[c, t], p + 'dFST_date': dates[used_t[t + 1]], p + 'dFST_ijk': sub_ijk[c],
            p + 'FST_start_at_max': f[c, 0], p + 'FST_at_max': f[c, t + 1],
            p + 'max_FST': f[cf, tf], p + 'FST_date': dates[used_t[tf]], p + 'FST_ijk': sub_ijk[cf],
            p + 'n_cells': int(m.sum()),
            p + 'n_inactive_cells': int(((cells['fault_id'] == fid).to_numpy() & ~active).sum()),
            p + 'n_tensile_cells': int(np.isnan(f).any(axis=1).sum()),
        })
        max_d.append(later[c, t]); max_f.append(f[cf, tf])
    row['max_dFST'] = max(max_d)
    row['max_FST'] = max(max_f)
    return row


def summarize_fst(rows, case_ids, skip_cases=None, errors=None):
    """
    One row per case of `case_ids` (in that order): the values of `rows` ({case id: row dict
    from fst_case_row}), and `fst_note` for every case without values ('skipped: <reason>',
    'not evaluated: <error>', or 'not evaluated').
    """
    skip_cases, errors = skip_cases or {}, errors or {}
    out = []
    for c in case_ids:
        if c in rows:
            out.append({'case': c, **rows[c], 'fst_note': ''})
        elif c in skip_cases:
            out.append({'case': c, 'fst_note': f'skipped: {skip_cases[c]}'})
        elif c in errors:
            out.append({'case': c, 'fst_note': f'not evaluated: {errors[c]}'})
        else:
            out.append({'case': c, 'fst_note': 'not evaluated'})
    df = pd.DataFrame(out)
    front = ['case', 'max_dFST', 'max_FST']
    cols = [c for c in front if c in df] + [c for c in df.columns if c not in front and c != 'fst_note'] + ['fst_note']
    return df[cols]


def read_existing(path, start_date_wanted=None, k_range=None, end_date_wanted=None):
    """
    Rows of an existing FST summary csv that hold values and were computed with the same
    settings (start and end date if given, layers), as {case id: row dict}; for resuming a batch.
    """
    path = Path(path)
    if not path.exists():
        return {}
    df = pd.read_csv(path, keep_default_na=False, na_values=[''])
    if 'max_dFST' not in df:
        return {}
    df = df[df['max_dFST'].notna()]
    kr = '' if k_range is None else f'{k_range[0]}-{k_range[1]}'
    df = df[df['k_range'].fillna('').astype(str) == kr]
    if start_date_wanted is not None:
        df = df[df['start_date'] == start_date_wanted]
    if end_date_wanted is not None:
        df = df[df['end_date_used'] == end_date_wanted]
    keep = [c for c in df.columns if c.startswith('fault') or c in ('max_dFST', 'max_FST') + FST_SETTING_COLUMNS]
    return {int(r['case']): {k: r[k] for k in keep} for _, r in df.iterrows()}
