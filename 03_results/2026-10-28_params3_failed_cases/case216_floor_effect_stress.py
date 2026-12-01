"""Case 216, third part: which stress component differs between the unfloored and the floored run?
Effective normal stress and shear traction on the fault cells (layers 2-22) at 2030 and 2060 in both runs,
and the field-wide difference of the principal effective stresses (and of the vertical displacement, if in
the sr3) at 2060. Read-only. Usage: python case216_floor_effect_stress.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from post_delta_cfs import load_fault_cells, read_fault_stress      # noqa: E402
from post_delta_fst import fault_stress_ratio                        # noqa: E402
from post_sr3_to_npy import sr3_to_npy                               # noqa: E402

G = root / '01_data' / 'geothermal_Vienna'
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
runs = {'poro0': F / '0_finished_runs_poro0' / 'case216.sr3', 'floor1e-3': F / 'case216.sr3'}
cells = load_fault_cells(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy', k_range=(2, 22))

comp = {}
for name, p in runs.items():
    S, active, dates = read_fault_stress(p, cells)
    used = cells[active].reset_index(drop=True)
    fst, sn, tau = fault_stress_ratio(S, used[['nx', 'ny', 'nz']].to_numpy())
    comp[name] = {'fst': fst, 'sn': sn, 'tau': tau, 'S': S}
fid = used.fault_id.to_numpy()
print('fault1 (layers 2-22), means over the cells; stresses in kPa, compression positive')
for n in runs:
    c = comp[n]; m = fid == 1
    print(f'{n}: sigma_n 2030 {c["sn"][m, 0].mean():.0f}, 2060 {c["sn"][m, 1].mean():.0f} (change {np.mean(c["sn"][m, 1] - c["sn"][m, 0]):+.1f}); '
          f'tau 2030 {c["tau"][m, 0].mean():.0f}, 2060 {c["tau"][m, 1].mean():.0f} (change {np.mean(c["tau"][m, 1] - c["tau"][m, 0]):+.1f}); '
          f'FST 2030 {np.nanmean(c["fst"][m, 0]):.4f}, 2060 {np.nanmean(c["fst"][m, 1]):.4f}')
for t, dt in enumerate(dates):
    dsn = comp['floor1e-3']['sn'][:, t] - comp['poro0']['sn'][:, t]
    dtau = comp['floor1e-3']['tau'][:, t] - comp['poro0']['tau'][:, t]
    for f_ in (0, 1):
        m = fid == f_
        print(f'{dt} fault{f_}: floor - poro0: sigma_n mean {dsn[m].mean():+.1f} (5-95 % {np.percentile(dsn[m], 5):+.1f} .. {np.percentile(dsn[m], 95):+.1f}), '
              f'tau mean {dtau[m].mean():+.1f} (5-95 % {np.percentile(dtau[m], 5):+.1f} .. {np.percentile(dtau[m], 95):+.1f})')
# the cells with the largest I loss
top = [(82, 93, 14), (82, 93, 13), (81, 96, 13), (82, 93, 12)]
print('\ncells with the largest I loss (1-based i, j, k): sigma_n and tau at 2030 / 2060 per run')
for ijk in top:
    r = used.index[(used.i == ijk[0] - 1) & (used.j == ijk[1] - 1) & (used.k == ijk[2] - 1)][0]
    s = '  '.join(f'{n}: sn {comp[n]["sn"][r, 0]:.0f}/{comp[n]["sn"][r, 1]:.0f} tau {comp[n]["tau"][r, 0]:.0f}/{comp[n]["tau"][r, 1]:.0f} '
                  f'FST {comp[n]["fst"][r, 0]:.4f}/{comp[n]["fst"][r, 1]:.4f}' for n in runs)
    print(f'  {ijk}: {s}')
# principal effective stresses of the same cells (eigenvalues of S)
print('\nprincipal effective stresses (max, int, min) of the cells above at 2060:')
for ijk in top:
    r = used.index[(used.i == ijk[0] - 1) & (used.j == ijk[1] - 1) & (used.k == ijk[2] - 1)][0]
    s = '  '.join(f'{n}: ' + ', '.join(f'{v:.0f}' for v in np.sort(np.linalg.eigvalsh(comp[n]["S"][r, 1]))[::-1]) for n in runs)
    print(f'  {ijk}: {s}')

# field-wide
props = ['STRESMXP', 'STRESINT', 'STRESMNP', 'VERDSPLGEO']
fields = {}
for name, p in runs.items():
    try:
        r, _ = sr3_to_npy(p, props, dtype=np.float64)
    except Exception as e:
        print(f'{name}: {type(e).__name__}: {e}; retrying without VERDSPLGEO')
        r, _ = sr3_to_npy(p, props[:3], dtype=np.float64)
    fields[name] = r
act = fields['poro0']['STRESMXP'][..., 0] != 0
print(f'\nfield-wide (active cells), floor - poro0 at 2060, and change 2030 -> 2060 per run')
for prop in fields['poro0']:
    a, b = fields['poro0'][prop], fields['floor1e-3'][prop]
    d60 = (b[..., 1] - a[..., 1])[act]; d30 = (b[..., 0] - a[..., 0])[act]
    print(f'{prop:10s}: 2030 diff max |.| {np.abs(d30).max():.3g} ({(np.abs(d30) > 1e-6).sum()} cells); 2060 diff mean {d60.mean():+.4g}, '
          f'5-95 % {np.percentile(d60, 5):+.4g} .. {np.percentile(d60, 95):+.4g}; change 2030->2060 poro0 {np.mean((a[..., 1] - a[..., 0])[act]):+.4g}, '
          f'floor {np.mean((b[..., 1] - b[..., 0])[act]):+.4g}')
