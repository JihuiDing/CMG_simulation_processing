"""Why did the porosity floor 1e-3 change I_dFST of case 216 (realization 557, layout S02) by -46 %?

Compares the unfloored run (0_finished_runs_poro0/case216.sr3) with the floored run (case216.sr3), read-only:
1. per fault cell (layers 2-22): FST at 2030 and 2060, dFST, and the contribution to I in both runs; where
   the two runs differ (i, j, k, fault), and how much of the I change comes from which cells;
2. pressure and temperature fields at 2030 and 2060: the difference between the runs, and where it is;
3. the floored cells of 557 (active, phi < 1e-3): location, distance to the fault cells and to the S02 wells.
Writes case216_floor_effect.csv (fault cells with |d(dFST)| > noise floor) and prints a summary.

Usage (Anaconda python): python case216_floor_effect.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from post_delta_cfs import load_fault_cells, read_fault_stress          # noqa: E402
from post_delta_fst import fault_stress_ratio                            # noqa: E402
from post_sr3_to_npy import sr3_to_npy                                   # noqa: E402
from pre_CMG_format_decompress import CMG_format_decompress              # noqa: E402

G = root / '01_data' / 'geothermal_Vienna'
S_ = G / 'processed' / 'pre_sim_dat_files'
F = S_ / 'DGSA_select_params3_dat_files'
runs = {'poro0': F / '0_finished_runs_poro0' / 'case216.sr3', 'floor1e-3': F / 'case216.sr3'}
coor = np.load(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy')   # (ni, nj, nk, >=6): x, y, z, fault id, ...
cl = pd.read_csv(F / '0_DGSA_select_params3_case_list.csv').set_index('case').loc[216]
wells = {w: (int(cl[f'{w}_I']) - 1, int(cl[f'{w}_J']) - 1) for w in ('INJ1', 'INJ2', 'INJ3', 'PRO1', 'PRO2', 'PRO3')}
noise = 1e-4

# 1. fault cells
cells = load_fault_cells(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy', k_range=(2, 22))
fst, act = {}, {}
for name, p in runs.items():
    S, active, dates = read_fault_stress(p, cells)
    used = cells[active].reset_index(drop=True)
    fst[name], _, _ = fault_stress_ratio(S, used[['nx', 'ny', 'nz']].to_numpy())
    act[name] = active
    print(f'{name}: grid dates {dates}, {active.sum()} of {len(cells)} fault cells active')
assert (act['poro0'] == act['floor1e-3']).all()
used = cells[act['poro0']].reset_index(drop=True)
d = {n: fst[n][:, 1] - fst[n][:, 0] for n in runs}
contrib = {n: np.where(np.nan_to_num(d[n]) > noise, np.nan_to_num(d[n]), 0) * used.area_m2.to_numpy() / 1e6 for n in runs}
for n in runs:
    for fid in (0, 1):
        m = used.fault_id.to_numpy() == fid
        print(f'{n}: fault{fid} I = {contrib[n][m].sum():.5f} km2, loaded cells {(contrib[n][m] > 0).sum()}, '
              f'tensile (NaN) 2030/2060: {np.isnan(fst[n][m, 0]).sum()}/{np.isnan(fst[n][m, 1]).sum()}')
    print(f'{n}: I total = {contrib[n].sum():.5f} km2')
dd = np.nan_to_num(d['floor1e-3']) - np.nan_to_num(d['poro0'])
t = used[['i', 'j', 'k', 'fault_id', 'area_m2']].copy()
for n in runs:
    t[f'FST2030_{n}'] = fst[n][:, 0]; t[f'FST2060_{n}'] = fst[n][:, 1]; t[f'dFST_{n}'] = d[n]; t[f'I_contrib_{n}'] = contrib[n]
t['d_dFST'] = dd
t['d_I_contrib'] = contrib['floor1e-3'] - contrib['poro0']
t[['i', 'j', 'k']] += 1   # 1-based for the report
sel = t[np.abs(t.d_dFST) > noise].sort_values('d_I_contrib')
sel.to_csv(Path(__file__).with_name('case216_floor_effect.csv'), index=False, float_format='%.6g')
print(f'\nfault cells where dFST differs by more than {noise}: {len(sel)} of {len(t)}; '
      f'sum of d_I_contrib {t.d_I_contrib.sum():.5f} km2 (= I change)')
print(f'  d_I_contrib < 0: {(t.d_I_contrib < 0).sum()} cells, {t.d_I_contrib[t.d_I_contrib < 0].sum():.5f} km2; '
      f'> 0: {(t.d_I_contrib > 0).sum()} cells, {t.d_I_contrib[t.d_I_contrib > 0].sum():.5f} km2')
print('  by fault and layer (d_I_contrib km2):')
print(t.groupby(['fault_id', 'k']).d_I_contrib.sum().loc[lambda s: s.abs() > 1e-5].round(5).to_string())
print('  i, j range of the cells with d_I_contrib < -5e-6 km2 (the largest losses; a cell is about 6e-4 km2):')
big = t[t.d_I_contrib < -5e-6]
print(f'    {len(big)} cells, i {big.i.min()}-{big.i.max()}, j {big.j.min()}-{big.j.max()}, k {sorted(big.k.unique())}')
print(sel.head(12).to_string(index=False, float_format=lambda v: f'{v:.4g}'))
print('  FST2030 identical?', np.allclose(np.nan_to_num(fst['poro0'][:, 0]), np.nan_to_num(fst['floor1e-3'][:, 0]), atol=1e-6),
      f"max |dFST2030| {np.nanmax(np.abs(fst['poro0'][:, 0] - fst['floor1e-3'][:, 0])):.2e}")

# 2. pressure and temperature fields
props = ['PRES', 'TEMP']
fields = {}
for name, p in runs.items():
    r, times = sr3_to_npy(p, props, dtype=np.float64)
    fields[name] = r
null = CMG_format_decompress(S_ / 'data_gridfiles' / '260403_JD_geothermal_flow_null_all.dat').reshape(coor.shape[:3], order='F') > 0
phi = CMG_format_decompress(S_ / 'data_properties' / 'JD_GEOTHERMAL_557_PORO.dat').reshape(coor.shape[:3], order='F')
low = null & (phi < 1e-3)
print(f'\n557: {low.sum()} floored active cells; layers {sorted(np.unique(np.where(low)[2]) + 1)}')
for prop in props:
    for ti, dt in enumerate(dates):
        diff = fields['floor1e-3'][prop][..., ti] - fields['poro0'][prop][..., ti]
        diff[~null] = 0
        a = np.abs(diff)
        idx = np.unravel_index(np.argmax(a), a.shape)
        print(f'{prop} {dt}: max |floor - poro0| {a.max():.4g} at (i,j,k) {tuple(int(x) + 1 for x in idx)}; '
              f'cells with |diff| > {"100 kPa" if prop == "PRES" else "1 C"}: {(a > (100 if prop == "PRES" else 1)).sum()}; '
              f'mean |diff| on floored cells {a[low].mean():.4g}, on the other active cells {a[null & ~low].mean():.4g}')
        if ti == 1:
            print(f'   value at that cell: poro0 {fields["poro0"][prop][idx + (ti,)]:.4g}, floor {fields["floor1e-3"][prop][idx + (ti,)]:.4g}; '
                  f'phi there {phi[idx]:.3g}, floored {low[idx]}')

# 3. floored cells vs fault cells and wells
fi, fj, fk = (cells[c].to_numpy() for c in ('i', 'j', 'k'))
li, lj, lk = np.where(low)
xyz = coor[..., :3]
fxyz = xyz[fi, fj, fk]; lxyz = xyz[li, lj, lk]
dist = np.sqrt(((lxyz[:, None, :] - fxyz[None, :, :]) ** 2).sum(-1))
near = dist.min(1)
print(f'\nfloored cells: distance to the nearest fault cell (layers 2-22): min {near.min():.0f} m, median {np.median(near):.0f} m; '
      f'{(near < 200).sum()} within 200 m, {(near < 500).sum()} within 500 m')
nf = cells.fault_id.to_numpy()[dist.argmin(1)]
print(f'  nearest fault of the cells within 500 m: fault0 {((near < 500) & (nf == 0)).sum()}, fault1 {((near < 500) & (nf == 1)).sum()}')
print(f'  i range {li.min() + 1}-{li.max() + 1}, j range {lj.min() + 1}-{lj.max() + 1}; by layer: '
      f'{dict(zip(*[x.tolist() for x in np.unique(lk + 1, return_counts=True)]))}')
for w, (wi, wj) in wells.items():
    wxyz = xyz[wi, wj, 4:20].mean(0)
    dw = np.sqrt(((lxyz - wxyz) ** 2).sum(-1))
    print(f'  {w} (i {wi + 1}, j {wj + 1}): nearest floored cell {dw.min():.0f} m, {(dw < 500).sum()} within 500 m, {(dw < 1000).sum()} within 1 km')
# floored cells adjacent to the fault cells that changed most
if len(big):
    bi, bj, bk = (big[c].to_numpy() - 1 for c in ('i', 'j', 'k'))
    bxyz = xyz[bi, bj, bk]
    db = np.sqrt(((lxyz[:, None, :] - bxyz[None, :, :]) ** 2).sum(-1)).min(1)
    print(f'  floored cells within 300 m of the fault cells with d_I_contrib < -5e-6: {(db < 300).sum()} '
          f'(their layers {sorted(np.unique(lk[db < 300] + 1))}, i {li[db < 300].min() + 1 if (db < 300).any() else "-"}-{li[db < 300].max() + 1 if (db < 300).any() else "-"})')
