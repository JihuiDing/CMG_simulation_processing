"""
Change of the fault stress ratio (FST) on the fault cells, read directly from the sr3.

    FST = |tau| / sigma_n'        (shear-stress magnitude over effective normal stress on the
                                   cell's own fault plane; no cohesion, as in the FSA notebooks
                                   and 03_results/2026-10-16_fault_stress_ratio/)
    dFST(t) = FST(t) - FST(start)

The stress tensors are rebuilt exactly as for delta CFS (`post_delta_cfs.read_fault_stress`:
effective principal stresses and directions from the sr3, per-cell fault planes from
`JD_geothermal_coor_faultid_dip_area.npy`). Slip is expected where FST reaches the friction
coefficient; the NSGA-II constraint is FST <= 0.6.

Output: ONE csv with one row per case (`fst_case_row`, `summarize_fst`), per fault
  fault<f>_max_dFST                largest increase of a cell over the grid times after the start
                                   date up to the end date
  fault<f>_dFST_date, _dFST_ijk    date and cell (i-j-k, 1-based) of that increase
  fault<f>_FST_start_at_max, fault<f>_FST_at_max   the ratio of that cell at the start and then
  fault<f>_max_FST, _FST_date, _FST_ijk   largest ratio of any cell at any of those times
  (the start included), for the constraint and as the "closest to failure" response
  fault<f>_max_FST_start           largest ratio of any cell at the start (the initial stress state alone)
  fault<f>_p99_FST                 area-weighted 99th percentile of the ratio over the cells, largest over
                                   those times (only with the area column; a check that max_FST is not
                                   one odd cell)
then max_dFST and max_FST over the faults, the dates used, cell counts and `fst_note`.

Area-integrated dFST (a second csv; `area_integral_case_row`, `summarize_area_integral`):

    I_f(t) = sum over the cells of fault f of  max(dFST(t), 0) x a      (km2)

  with dFST <= noise_floor counted as 0 and a the fault-plane area in the cell (column 6 of the
  coordinate npy, `post_delta_cfs.fault_cell_area`). I is the area under the curve "fault area
  where dFST exceeds s" over all s, so it needs no patch size or threshold; it rises with how
  much and how widely a fault is loaded. Default layers 2-22 (k1 and k23 are thick boundary
  layers, 03_results/2026-10-24_dgsa_dfst_poisson/). Per fault, at the time of its maximum:
  fault<f>_dFST_area_integral_km2, _area_integral_date, _loaded_area_km2 (dFST > noise floor),
  _mean_dFST_loaded (I / loaded area), _max_FST_loaded (largest ratio of a loaded cell),
  _max_FST, _FST_date, _FST_ijk (largest ratio of any cell at any time from the start, start
  included: the same value as fault<f>_max_FST of the dFST csv, for the constraint FST <= 0.6),
  _max_FST_start (largest ratio at the start), _fault_area_km2, cell counts; then
  dFST_area_integral_km2 = max over the times of the sum over the faults (the objective), its
  date, max_FST over the faults, the settings and `dfst_ai_note`.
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


def weighted_quantile(values, weights, q):
    """
    Quantile q (0-1) of `values` with `weights` (e.g. cell areas): the smallest value whose
    cumulative weight reaches q of the total. NaN values are left out; all NaN gives NaN.
    """
    v = np.asarray(values, float)
    w = np.asarray(weights, float)
    ok = np.isfinite(v)
    if not ok.any():
        return np.nan
    order = np.argsort(v[ok])
    v, w = v[ok][order], w[ok][order]
    cw = np.cumsum(w)
    return v[np.searchsorted(cw, q * cw[-1], side='left')]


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
    date, the cell's FST at the start and then, the maximum FST of any cell (start included) and
    at the start only, and (if `cells` has area_m2) the area-weighted 99th percentile of FST.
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
            p + 'max_FST_start': np.nanmax(f[:, 0]) if np.isfinite(f[:, 0]).any() else np.nan,
        })
        if 'area_m2' in used:
            a = used['area_m2'].to_numpy()[m]
            row[p + 'p99_FST'] = np.nanmax([weighted_quantile(f[:, j], a, 0.99) for j in range(f.shape[1])])
        row.update({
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


# ------------------------------------------------------------ area-integrated dFST --

AREA_INTEGRAL_SETTING_COLUMNS = ('start_date', 'end_date_used', 'k_range', 'noise_floor')


def dfst_area_integral(fst, area_m2, fault_id, used_t, noise_floor=1e-4):
    """
    Area-integrated dFST per fault and time from the stress ratios of the fault cells.

    fst      : (n_cells, n_times) stress ratio (NaN for tensile cells)
    area_m2  : (n_cells,) fault-plane area per cell
    fault_id : (n_cells,) fault id per cell
    used_t   : time indices, the first being the reference (start) time

    Returns {fault id: dict of arrays over the times after the start: 'I_km2', 'loaded_km2',
    'max_FST_loaded', and 'fault_area_km2', 'n_cells', 'n_tensile_cells', 'max_FST' (largest ratio
    of any cell at any time of used_t, start included), 'max_FST_cell' (row of `fst`) and
    'max_FST_time' (position in used_t) of it, 'max_FST_start'}. A cell's increase counts only
    above noise_floor; a cell without a ratio (tensile) at a time counts as 0.
    """
    fst = np.asarray(fst, float)
    area = np.asarray(area_m2, float)
    fault_id = np.asarray(fault_id)
    if np.isnan(area).any() or (area <= 0).any():
        raise ValueError("fault cells without a positive area (use JD_geothermal_coor_faultid_dip_area.npy)")
    f = fst[:, used_t]
    d = f[:, 1:] - f[:, :1]
    loaded = np.nan_to_num(d, nan=0.0) > noise_floor            # (n_cells, n_later_times)
    out = {}
    for fid in sorted(np.unique(fault_id)):
        m = fault_id == fid
        dm, lm, am = d[m], loaded[m], area[m][:, None]
        with np.errstate(invalid='ignore'):
            fl = np.where(lm, f[m][:, 1:], np.nan)
        out[int(fid)] = {
            'I_km2': (np.where(lm, dm, 0.0) * am).sum(axis=0) / 1e6,
            'loaded_km2': np.where(lm, am, 0.0).sum(axis=0) / 1e6,
            'max_FST_loaded': np.array([np.nanmax(c) if np.isfinite(c).any() else np.nan for c in fl.T]),
            'fault_area_km2': area[m].sum() / 1e6,
            'n_cells': int(m.sum()),
            'n_tensile_cells': int(np.isnan(f[m]).any(axis=1).sum()),
        }
        fm = f[m]
        if np.isfinite(fm).any():
            c, t = np.unravel_index(np.nanargmax(fm), fm.shape)
            out[int(fid)].update({'max_FST': fm[c, t], 'max_FST_cell': int(np.flatnonzero(m)[c]), 'max_FST_time': int(t),
                                  'max_FST_start': np.nanmax(fm[:, 0]) if np.isfinite(fm[:, 0]).any() else np.nan})
        else:
            out[int(fid)].update({'max_FST': np.nan, 'max_FST_cell': -1, 'max_FST_time': -1, 'max_FST_start': np.nan})
    return out


def area_integral_case_row(sr3_path, cells, start_date=None, end_date=None, k_range=None, noise_floor=1e-4,
                           n_retries=2, copy_local_first=False):
    """
    One row (dict) of the area-integrated dFST for one case (see the module docstring).
    `cells` from post_delta_cfs.load_fault_cells on the file with the area column, already
    restricted to the layers; `k_range` is only recorded.
    """
    if 'area_m2' not in cells:
        raise ValueError("cells have no area_m2 column (load JD_geothermal_coor_faultid_dip_area.npy)")
    S, active, dates = read_fault_stress(sr3_path, cells, n_retries=n_retries, copy_local_first=copy_local_first)
    r, used_t = _times_used(dates, start_date, end_date)
    used = cells[active].reset_index(drop=True)
    fst, _, _ = fault_stress_ratio(S, used[['nx', 'ny', 'nz']].to_numpy())
    res = dfst_area_integral(fst, used['area_m2'].to_numpy(), used['fault_id'].to_numpy(), used_t, noise_floor)
    later = [dates[t] for t in used_t[1:]]
    ijk = (used['i'] + 1).astype(str) + '-' + (used['j'] + 1).astype(str) + '-' + (used['k'] + 1).astype(str)
    row = {'start_date': dates[r], 'end_date_used': dates[used_t[-1]],
           'k_range': '' if k_range is None else f'{k_range[0]}-{k_range[1]}', 'noise_floor': noise_floor}
    total = np.zeros(len(later))
    for fid, v in res.items():
        t = int(np.argmax(v['I_km2']))
        p = f'fault{fid}_'
        row.update({
            p + 'dFST_area_integral_km2': v['I_km2'][t], p + 'area_integral_date': later[t],
            p + 'loaded_area_km2': v['loaded_km2'][t],
            p + 'mean_dFST_loaded': v['I_km2'][t] / v['loaded_km2'][t] if v['loaded_km2'][t] > 0 else 0.0,
            p + 'max_FST_loaded': np.nanmax(v['max_FST_loaded']) if np.isfinite(v['max_FST_loaded']).any() else np.nan,
            p + 'max_FST': v['max_FST'],
            p + 'FST_date': dates[used_t[v['max_FST_time']]] if v['max_FST_time'] >= 0 else '',
            p + 'FST_ijk': ijk.iloc[v['max_FST_cell']] if v['max_FST_cell'] >= 0 else '',
            p + 'max_FST_start': v['max_FST_start'],
            p + 'fault_area_km2': v['fault_area_km2'], p + 'n_cells': v['n_cells'],
            p + 'n_inactive_cells': int(((cells['fault_id'] == fid).to_numpy() & ~active).sum()),
            p + 'n_tensile_cells': v['n_tensile_cells'],
        })
        total += v['I_km2']
    t = int(np.argmax(total))
    row['dFST_area_integral_km2'] = total[t]
    row['area_integral_date'] = later[t]
    row['max_FST'] = np.nanmax([v['max_FST'] for v in res.values()])
    return row


def summarize_area_integral(rows, case_ids, skip_cases=None, errors=None):
    """
    One row per case of `case_ids`: the values of `rows` ({case id: row of
    area_integral_case_row}), and `dfst_ai_note` for every case without values.
    """
    skip_cases, errors = skip_cases or {}, errors or {}
    out = []
    for c in case_ids:
        if c in rows:
            out.append({'case': c, **rows[c], 'dfst_ai_note': ''})
        elif c in skip_cases:
            out.append({'case': c, 'dfst_ai_note': f'skipped: {skip_cases[c]}'})
        elif c in errors:
            out.append({'case': c, 'dfst_ai_note': f'not evaluated: {errors[c]}'})
        else:
            out.append({'case': c, 'dfst_ai_note': 'not evaluated'})
    df = pd.DataFrame(out)
    front = [c for c in ('case', 'dFST_area_integral_km2', 'area_integral_date', 'max_FST') if c in df]
    return df[front + [c for c in df.columns if c not in front and c != 'dfst_ai_note'] + ['dfst_ai_note']]


def read_existing_area_integral(path, start_date_wanted=None, k_range=None, end_date_wanted=None, noise_floor=1e-4):
    """
    Rows of an existing area-integral csv with values and the same settings, {case id: row dict}.
    Rows without max_FST (csv written before 2026-11-03) are left out, so they are recomputed.
    """
    path = Path(path)
    if not path.exists():
        return {}
    df = pd.read_csv(path, keep_default_na=False, na_values=[''])
    if 'dFST_area_integral_km2' not in df or 'max_FST' not in df:
        return {}
    df = df[df['dFST_area_integral_km2'].notna() & df['max_FST'].notna()]
    kr = '' if k_range is None else f'{k_range[0]}-{k_range[1]}'
    df = df[(df['k_range'].fillna('').astype(str) == kr) & np.isclose(df['noise_floor'].astype(float), noise_floor)]
    if start_date_wanted is not None:
        df = df[df['start_date'] == start_date_wanted]
    if end_date_wanted is not None:
        df = df[df['end_date_used'] == end_date_wanted]
    keep = [c for c in df.columns if c.startswith('fault') or c in ('dFST_area_integral_km2', 'area_integral_date', 'max_FST')
            + AREA_INTEGRAL_SETTING_COLUMNS]
    return {int(r['case']): {k: r[k] for k in keep} for _, r in df.iterrows()}
