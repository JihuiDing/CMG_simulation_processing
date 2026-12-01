"""
Change in Coulomb failure stress (delta CFS) on the fault cells, read directly from CMG sr3 files.

For every fault cell and grid-output time, the effective stress tensor is rebuilt from the
principal stresses and directions stored in the sr3 and resolved on the cell's own fault
plane (per-cell dip and dip azimuth). Relative to a reference time (`start_date`; default the
first grid output, i.e. the start of the run):

    delta CFS = delta tau - mu * delta sigma_n'

  sigma_n'  effective normal stress on the fault plane (compression positive), so
            delta sigma_n' already contains the pore-pressure change
            (delta sigma_n' = delta sigma_n - delta P for CMG's effective stress)
  delta tau shear stress change resolved in the slip direction, taken as the direction
            of the initial shear traction on the plane (shear='slip_direction', default),
            or the change in shear-stress magnitude |tau(t)| - |tau(t0)| (shear='magnitude')
  mu        friction coefficient

Positive delta CFS moves a fault cell towards failure. Cohesion cancels in the change.

sr3 inputs (`*OUTSRF *GRID STRESMXP STRESMNP STRESINT PRMXDIR PRMNDIR`):
  STRESMXP, STRESINT, STRESMNP   effective principal stresses, kPa, + for compressive
                                 (STARS manual 2024.20, *OUTSRF)
  MXSTRDIRX/Y/Z, MNSTRDIRX/Y/Z   unit vectors of the maximum and minimum principal stress
                                 (written by PRMXDIR / PRMNDIR); the intermediate one is
                                 their cross product
Frame of the direction vectors: x = east, y = north, z = up (not documented by CMG; inferred
on the param_clustering runs, 03_results/2026-10-14_delta_cfs/):
  - at t0 the maximum principal stress is vertical and the minimum one horizontal at azimuth
    SH_azi + 90 (clockwise from +y, with x increasing with i and y with j), which rules out a
    single mirrored horizontal axis
  - after cooling (thermal strain > 10x the poroelastic strain at the injectors), the maximum
    principal stress tilts towards the injectors above the reservoir and away from them below
    it, separately in x and in y; a contracting zone pulls the rock around it inwards, which
    gives these signs only in a z-up frame

Fault cells and geometry: `JD_geothermal_coor_faultid_dip_area.npy` (CMG cell order), column 3 =
fault id, 4 = dip angle, 5 = dip azimuth (down-dip direction, degrees clockwise from north;
checked against planes fitted to the Petrel fault-surface points within 300 m of each cell:
median |difference| 0.2-0.4 deg in dip and 0.8-1.5 deg in azimuth,
03_results/2026-10-26_fault_dip_check/), 6 = fault-plane area in the cell (m2,
`fault_cell_area`; built in post1_extract_grid_coor_faultid_dip_area.ipynb Step 5). Fault cells that
are inactive in the run (no stress) are left out.

Signs that do not matter: of a principal direction vector (v and -v give the same tensor) and
of the fault normal (n and -n give the same sigma_n' and delta tau).
"""

import time
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import h5py

from post_sr3_to_npy import sr3_to_npy, copy_verified, get_grid_times
from post_check_sim_outputs import sr3_date_to_iso

PRINCIPAL_PROPERTIES = ('STRESMXP', 'STRESINT', 'STRESMNP',
                        'MXSTRDIRX', 'MXSTRDIRY', 'MXSTRDIRZ',
                        'MNSTRDIRX', 'MNSTRDIRY', 'MNSTRDIRZ')
SHEAR_MODES = ('slip_direction', 'magnitude')
KPA_TO_MPA = 1.0e-3


# ------------------------------------------------------------------ fault cells --

def fault_normals(dip_deg, dip_azimuth_deg):
    """
    Upward unit normals (east, north, up) of planes with the given dip and dip azimuth
    (degrees, azimuth clockwise from north). Shape (..., 3).
    """
    d, a = np.radians(np.asarray(dip_deg, float)), np.radians(np.asarray(dip_azimuth_deg, float))
    return np.stack([np.sin(d) * np.sin(a), np.sin(d) * np.cos(a), np.cos(d)], axis=-1)


def fault_cell_area(block_size, normals):
    """
    Fault-plane area (m2) per fault cell: V / (|nx| dx + |ny| dy + |nz| dz), the mean area of a
    plane with unit normal n inside each cell it crosses on a grid of cells dx x dy x dz (the
    denominator is the cell's width along n). block_size (..., 3) = dx, dy, dz in m (sr3
    GRID/BLOCKSIZE), normals (..., 3).
    """
    b, n = np.asarray(block_size, float), np.abs(np.asarray(normals, float))
    return b.prod(axis=-1) / (n * b).sum(axis=-1)


def load_fault_cells(coor_fault_path, fault_ids=None, k_range=None):
    """
    Fault cells from the coordinate/fault npy (n_i, n_j, n_k, >=6), CMG order.

    fault_ids : faults to keep, e.g. [0, 1]; None keeps every fault id in the file
    k_range   : (k_top, k_bot), 1-based inclusive, to keep only these layers; None keeps all

    Returns a DataFrame with one row per cell: i, j, k (0-based), fault_id, dip_deg,
    dip_azimuth_deg, the normal components nx, ny, nz, and area_m2 (fault-plane area in the
    cell) if the file has column 6 (JD_geothermal_coor_faultid_dip_area.npy).
    """
    coor = np.load(coor_fault_path)
    if coor.ndim != 4 or coor.shape[-1] < 6:
        raise ValueError(f"expected (n_i, n_j, n_k, >=6) with fault id, dip, dip azimuth; got {coor.shape}")
    fid = coor[..., 3]
    mask = ~np.isnan(fid)
    if fault_ids is not None:
        mask &= np.isin(fid, list(fault_ids))
    if k_range is not None:
        k = np.arange(coor.shape[2])
        mask &= ((k >= k_range[0] - 1) & (k <= k_range[1] - 1))[None, None, :]
    ijk = np.argwhere(mask)
    cells = pd.DataFrame(ijk, columns=['i', 'j', 'k'])
    cells['fault_id'] = fid[mask].astype(int)
    cells['dip_deg'] = coor[..., 4][mask]
    cells['dip_azimuth_deg'] = coor[..., 5][mask]
    if cells[['dip_deg', 'dip_azimuth_deg']].isna().any().any():
        raise ValueError("fault cells without dip or dip azimuth")
    n = fault_normals(cells['dip_deg'].to_numpy(), cells['dip_azimuth_deg'].to_numpy())
    cells['nx'], cells['ny'], cells['nz'] = n[:, 0], n[:, 1], n[:, 2]
    if coor.shape[-1] >= 7:
        cells['area_m2'] = coor[..., 6][mask]
    return cells


# ---------------------------------------------------------------- stress tensor --

def stress_tensors(s_max, s_int, s_min, v_max, v_min):
    """
    Effective stress tensors S = sum_k s_k v_k v_k^T from principal values (...,) and the
    unit directions of the maximum and minimum principal stress (..., 3). The intermediate
    direction is v_max x v_min. Returns (..., 3, 3).
    """
    v_max = np.asarray(v_max, float)
    v_min = np.asarray(v_min, float)
    v_int = np.cross(v_max, v_min)
    v_int /= np.linalg.norm(v_int, axis=-1, keepdims=True)
    S = np.zeros(v_max.shape[:-1] + (3, 3))
    for s, v in ((s_max, v_max), (s_int, v_int), (s_min, v_min)):
        S += np.asarray(s, float)[..., None, None] * v[..., :, None] * v[..., None, :]
    return S


def resolve_on_plane(S, normals):
    """
    Effective normal stress (compression positive) and shear traction vector on planes.
    S (n_cells, n_times, 3, 3), normals (n_cells, 3).
    Returns sigma_n (n_cells, n_times) and tau_vec (n_cells, n_times, 3).
    """
    n = np.asarray(normals, float)[:, None, :]
    t = np.einsum('ctab,cb->cta', S, normals)
    sigma_n = np.sum(t * n, axis=-1)
    tau_vec = t - sigma_n[..., None] * n
    return sigma_n, tau_vec


def delta_cfs(S, normals, friction_coefficient=0.6, shear='slip_direction', min_tau0=1e-6,
              ref_index=0):
    """
    delta CFS of every cell and time relative to time index `ref_index` (the start date).
    The slip direction is the shear direction at that time.

    S : (n_cells, n_times, 3, 3) effective stress, kPa; normals (n_cells, 3)
    Returns a dict of (n_cells, n_times) arrays in kPa: 'dcfs', 'dtau', 'dsigma_n', plus
    'sigma_n' and 'tau' (shear magnitude) for reference, and 'n_fallback', the number of
    cells whose initial shear stress is below `min_tau0` kPa (no defined slip direction;
    the magnitude change is used for them).
    """
    if shear not in SHEAR_MODES:
        raise ValueError(f"shear must be one of {SHEAR_MODES}, got {shear!r}")
    r = ref_index
    sigma_n, tau_vec = resolve_on_plane(S, normals)
    tau = np.linalg.norm(tau_vec, axis=-1)
    dtau_mag = tau - tau[:, r:r + 1]
    fallback = tau[:, r] < min_tau0
    if shear == 'slip_direction':
        s0 = tau_vec[:, r, :] / np.where(fallback, 1.0, tau[:, r])[:, None]
        dtau = np.einsum('cta,ca->ct', tau_vec - tau_vec[:, r:r + 1, :], s0)
        dtau[fallback] = dtau_mag[fallback]
    else:
        dtau = dtau_mag
    dsigma_n = sigma_n - sigma_n[:, r:r + 1]
    return {'dcfs': dtau - friction_coefficient * dsigma_n, 'dtau': dtau, 'dsigma_n': dsigma_n,
            'sigma_n': sigma_n, 'tau': tau, 'n_fallback': int(fallback.sum())}


# ------------------------------------------------------------------------ sr3 --

def grid_dates(sr3_path):
    """Grid-output dates ('YYYY-MM-DD') of an sr3, without reading any property."""
    with h5py.File(sr3_path, 'r') as f:
        return [sr3_date_to_iso(t[3]) for t in get_grid_times(f)]


def start_index(dates, start_date=None):
    """
    Time index of `start_date` ('YYYY-MM-DD') in the grid-output dates; None gives 0 (the
    first grid output, the start of the run). Raises if it is not a grid-output date, or is
    the last one (no later time to compare with).
    """
    if start_date is None:
        r = 0
    elif start_date in dates:
        r = dates.index(start_date)
    else:
        raise ValueError(f"start_date {start_date} is not a grid-output date; available: {dates}")
    if r >= len(dates) - 1:
        raise ValueError(f"start_date {dates[r]} is the last grid-output date ({dates}); "
                         f"delta CFS needs a later one")
    return r


def read_fault_stress(sr3_path, cells, n_retries=2, copy_local_first=False, local_work_dir=None):
    """
    Effective stress tensors on the fault cells from one sr3.

    Reads PRINCIPAL_PROPERTIES with post_sr3_to_npy.sr3_to_npy (every grid time is checked;
    a damaged sr3 raises). Retries after a read error (reads over Z: can fail transiently);
    `copy_local_first` reads an md5-verified local copy instead.

    Returns (S, active, dates): S (n_active_cells, n_times, 3, 3) in kPa for the cells of
    `cells` that are active in the run, the boolean mask of those cells (len(cells)), and
    the grid-output dates ('YYYY-MM-DD').
    """
    src = Path(sr3_path)
    if not src.is_file():
        raise FileNotFoundError(f"Case not found: {src}")
    last_error = None
    for attempt in range(n_retries + 1):
        tmp_ctx = None
        try:
            path = src
            if copy_local_first:
                tmp_ctx = tempfile.TemporaryDirectory(dir=local_work_dir)
                path = Path(tmp_ctx.name) / src.name
                copy_verified(src, path)
            results, times = sr3_to_npy(path, list(PRINCIPAL_PROPERTIES), dtype=np.float64)
            break
        except (OSError, KeyError, RuntimeError) as e:
            last_error = e
            if attempt < n_retries:
                time.sleep(1)
        finally:
            if tmp_ctx is not None:
                tmp_ctx.cleanup()
    else:
        raise RuntimeError(f"could not read {src.name} after {n_retries + 1} attempts "
                           f"({type(last_error).__name__}: {last_error})") from last_error

    i, j, k = (cells[c].to_numpy() for c in ('i', 'j', 'k'))
    v = {p: results[p][i, j, k, :] for p in PRINCIPAL_PROPERTIES}   # (n_cells, n_times)
    # inactive cells hold zeros (no stress, no direction) at every time
    active = (v['STRESMXP'] != 0).all(axis=1)
    v_max = np.stack([v[f'MXSTRDIR{a}'][active] for a in 'XYZ'], axis=-1)
    v_min = np.stack([v[f'MNSTRDIR{a}'][active] for a in 'XYZ'], axis=-1)
    for name, vec in (('MXSTRDIR', v_max), ('MNSTRDIR', v_min)):
        norm = np.linalg.norm(vec, axis=-1)
        if np.abs(norm - 1).max() > 1e-3:
            raise ValueError(f"{src.name}: {name} is not a unit vector (|v| {norm.min():.4f}-{norm.max():.4f})")
    if np.abs(np.sum(v_max * v_min, axis=-1)).max() > 1e-3:
        raise ValueError(f"{src.name}: MXSTRDIR and MNSTRDIR are not orthogonal")
    S = stress_tensors(v['STRESMXP'][active], v['STRESINT'][active], v['STRESMNP'][active],
                       v_max, v_min)
    dates = [sr3_date_to_iso(t[3]) for t in times]
    return S, active, dates


# --------------------------------------------------------------------- per case --

def fault_max_table(result, cells, dates, case_name, ref_index=0):
    """
    One row per fault and grid time after the start date (`dates[ref_index]`, written in
    the column `start_date`): the fault cell with the largest delta CFS
    (location 1-based, CMG style; its delta tau and delta sigma_n'), plus the 99th
    percentile and mean over the fault's cells. Stresses in MPa.
    """
    rows = []
    for fid in sorted(cells['fault_id'].unique()):
        m = (cells['fault_id'] == fid).to_numpy()
        sub = cells[m]
        for t in range(ref_index + 1, len(dates)):
            d = result['dcfs'][m, t]
            c = int(np.argmax(d))
            rows.append({
                'case': case_name, 'fault_id': int(fid), 'start_date': dates[ref_index],
                'date': dates[t], 'n_cells': int(m.sum()),
                'max_dCFS_MPa': d[c] * KPA_TO_MPA,
                'i': int(sub['i'].iloc[c]) + 1, 'j': int(sub['j'].iloc[c]) + 1, 'k': int(sub['k'].iloc[c]) + 1,
                'dtau_at_max_MPa': result['dtau'][m, t][c] * KPA_TO_MPA,
                'dsigma_n_eff_at_max_MPa': result['dsigma_n'][m, t][c] * KPA_TO_MPA,
                'p99_dCFS_MPa': np.percentile(d, 99) * KPA_TO_MPA,
                'mean_dCFS_MPa': d.mean() * KPA_TO_MPA,
                'min_dCFS_MPa': d.min() * KPA_TO_MPA,
            })
    return pd.DataFrame(rows)


def delta_cfs_case(sr3_path, cells, friction_coefficient=0.6, shear='slip_direction',
                   start_date=None, out_csv=None, cell_values_path=None, n_retries=2,
                   copy_local_first=False):
    """
    delta CFS for one case: read the sr3, compute every fault cell and time relative to
    `start_date` (a grid-output date, 'YYYY-MM-DD'; None = the first grid output, the start
    of the run), and return (and write to `out_csv`) the per-fault maximum table of
    `fault_max_table`.

    cell_values_path : if given, also save every active fault cell's values to this npz
                       (i, j, k 0-based, fault_id, dates, start_date, dcfs/dtau/dsigma_n in
                       kPa relative to the start date, shape (n_cells, n_times))
    """
    case_name = Path(sr3_path).stem
    S, active, dates = read_fault_stress(sr3_path, cells, n_retries=n_retries,
                                         copy_local_first=copy_local_first)
    r = start_index(dates, start_date)
    used = cells[active].reset_index(drop=True)
    normals = used[['nx', 'ny', 'nz']].to_numpy()
    res = delta_cfs(S, normals, friction_coefficient=friction_coefficient, shear=shear, ref_index=r)
    table = fault_max_table(res, used, dates, case_name, ref_index=r)
    table['n_inactive_cells'] = table['fault_id'].map(
        cells.loc[~active, 'fault_id'].value_counts()).fillna(0).astype(int)
    if out_csv is not None:
        Path(out_csv).parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(out_csv, index=False, float_format='%.6f')
    if cell_values_path is not None:
        Path(cell_values_path).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cell_values_path, i=used['i'].to_numpy(), j=used['j'].to_numpy(),
                            k=used['k'].to_numpy(), fault_id=used['fault_id'].to_numpy(),
                            dates=np.array(dates), start_date=dates[r], dcfs_kPa=res['dcfs'].astype(np.float32),
                            dtau_kPa=res['dtau'].astype(np.float32),
                            dsigma_n_kPa=res['dsigma_n'].astype(np.float32))
    return table


def summarize_cases(tables, case_ids, end_date=None, skip_cases=None, errors=None):
    """
    One row per case (all of `case_ids`): the maximum delta CFS of each fault over the grid
    times after the start date (up to `end_date`), its date, and the maximum over all
    faults. The column `start_date` gives each case's reference date.

    tables     : {case id: table from delta_cfs_case}
    end_date   : 'YYYY-MM-DD'; a case whose grid output does not reach it gets no value,
                 so every case is compared over the same period. None uses all times
    skip_cases : {case id: reason} not evaluated (e.g. use_case = n)
    errors     : {case id: message} for cases that could not be read
    The column `dcfs_note` says why a case has no value.
    """
    skip_cases, errors = skip_cases or {}, errors or {}
    fault_ids = sorted({f for t in tables.values() for f in t['fault_id'].unique()})
    rows = []
    for cid in case_ids:
        row = {'case': cid}
        note = ''
        if cid in skip_cases:
            note = f'skipped: {skip_cases[cid]}'
        elif cid in errors:
            note = f'not evaluated: {errors[cid]}'
        elif cid not in tables:
            note = 'not evaluated'
        else:
            t = tables[cid]
            row['start_date'] = t['start_date'].iloc[0]
            if end_date is not None:
                if t['date'].max() < end_date:
                    note = f"grid output ends {t['date'].max()}, short of {end_date}"
                t = t[t['date'] <= end_date]
        if not note:
            for f in fault_ids:
                tf = t[t['fault_id'] == f]
                best = tf.loc[tf['max_dCFS_MPa'].idxmax()]
                row[f'fault{f}_max_dCFS_MPa'] = best['max_dCFS_MPa']
                row[f'fault{f}_date'] = best['date']
                row[f'fault{f}_ijk'] = f"{best['i']}-{best['j']}-{best['k']}"
            row['max_dCFS_MPa'] = max(row[f'fault{f}_max_dCFS_MPa'] for f in fault_ids)
        row['dcfs_note'] = note
        rows.append(row)
    cols = (['case', 'start_date'] + [c for f in fault_ids for c in (f'fault{f}_max_dCFS_MPa', f'fault{f}_date', f'fault{f}_ijk')]
            + ['max_dCFS_MPa', 'dcfs_note'])
    return pd.DataFrame(rows).reindex(columns=cols)
