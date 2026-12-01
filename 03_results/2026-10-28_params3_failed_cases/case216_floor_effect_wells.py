"""Case 216, second part: well histories and the pressure / temperature change on fault1 in the unfloored
(0_finished_runs_poro0) and floored (floor 1e-3) runs. Read-only.
1. WELLS time series of both sr3: operating mode, BHP and water rate per well; when do the runs diverge and
   which well changes control.
2. PRES and TEMP on the fault cells (layers 2-22): change 2030 -> 2060 per run, difference between the runs,
   and how the per-cell change of dFST (case216_floor_effect.csv) relates to the pressure and temperature
   differences. Fields saved to <scratch>/case216_fields.npz.
Usage: python case216_floor_effect_wells.py <scratch folder>
"""
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from extract_energy_water_from_sr3 import WELLS_GROUP, _dates_for   # noqa: E402
from post_delta_cfs import load_fault_cells                          # noqa: E402
from post_sr3_to_npy import sr3_to_npy                               # noqa: E402

G = root / '01_data' / 'geothermal_Vienna'
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
runs = {'poro0': F / '0_finished_runs_poro0' / 'case216.sr3', 'floor1e-3': F / 'case216.sr3'}
scratch = Path(sys.argv[1])

# 1. well histories
series = {}
for name, p in runs.items():
    with h5py.File(p, 'r') as f:
        g = f[WELLS_GROUP]
        wells = [o.decode().strip() for o in g['Origins'][:]]
        variables = [v.decode().strip() for v in g['Variables'][:]]
        data = g['Data'][:]                                   # (ntime, nvar, nwell)
        t = pd.DatetimeIndex(_dates_for(f, g['Timesteps'][:]))
    if name == 'poro0':
        print('WELLS variables:', variables)
    series[name] = {'t': t, 'wells': wells, 'variables': variables, 'data': data}
bhp_var = next(v for v in series['poro0']['variables'] if re.fullmatch(r'(WELL)?BHP|BHP.*', v))
rate_var = next((v for v in series['poro0']['variables'] if v in ('WATRATSC', 'WATRATRC')), None)
print(f'using BHP variable {bhp_var!r}, water rate variable {rate_var!r}\n')
for w in series['poro0']['wells']:
    rows = []
    for name, s in series.items():
        iw = s['wells'].index(w)
        op = s['data'][:, s['variables'].index('WELLOPMO'), iw]
        bhp = s['data'][:, s['variables'].index(bhp_var), iw]
        rate = s['data'][:, s['variables'].index(rate_var), iw] if rate_var else np.full(len(op), np.nan)
        df = pd.DataFrame({'date': s['t'], f'op_{name}': op, f'bhp_{name}': bhp, f'rate_{name}': rate}).set_index('date')
        rows.append(df)
    m = rows[0].join(rows[1], how='outer')
    changes = m[(m.op_poro0 != m['op_floor1e-3'])]
    print(f'{w}: operating mode codes poro0 {sorted(set(m.op_poro0.dropna().astype(int)))}, floor {sorted(set(m["op_floor1e-3"].dropna().astype(int)))}; '
          f'dates with a different mode: {len(changes)} (first {changes.index.min().date() if len(changes) else "-"}, last {changes.index.max().date() if len(changes) else "-"})')
    yearly = m[m.index.month.isin([1]) & (m.index.day == 1)]
    if w in ('PRO2', 'INJ1', 'PRO1'):
        print(yearly.loc['2032':'2042'].to_string(float_format=lambda v: f'{v:.4g}'))

# 2. pressure and temperature on the fault cells
cells = load_fault_cells(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy', k_range=(2, 22))
fields = {}
for name, p in runs.items():
    r, times = sr3_to_npy(p, ['PRES', 'TEMP'], dtype=np.float64)
    fields[name] = {k: v for k, v in r.items()}
np.savez_compressed(scratch / 'case216_fields.npz', **{f'{n}_{k}': v for n, d in fields.items() for k, v in d.items()})
i, j, k = (cells[c].to_numpy() for c in ('i', 'j', 'k'))
eff = pd.read_csv(Path(__file__).with_name('case216_floor_effect.csv'))   # cells with |d_dFST| > noise, 1-based
t = cells[['i', 'j', 'k', 'fault_id']].copy()
for n in runs:
    t[f'dP_{n}'] = fields[n]['PRES'][i, j, k, 1] - fields[n]['PRES'][i, j, k, 0]
    t[f'dT_{n}'] = fields[n]['TEMP'][i, j, k, 1] - fields[n]['TEMP'][i, j, k, 0]
    t[f'P2060_{n}'] = fields[n]['PRES'][i, j, k, 1]
t['d_dP'] = t['dP_floor1e-3'] - t.dP_poro0
t['d_dT'] = t['dT_floor1e-3'] - t.dT_poro0
for fid in (0, 1):
    m = t.fault_id == fid
    print(f'\nfault{fid}: dP 2030->2060 (kPa): poro0 mean {t.dP_poro0[m].mean():.1f} (min {t.dP_poro0[m].min():.0f}, max {t.dP_poro0[m].max():.0f}); '
          f'floor mean {t["dP_floor1e-3"][m].mean():.1f}; difference floor - poro0: mean {t.d_dP[m].mean():.1f}, min {t.d_dP[m].min():.1f}, max {t.d_dP[m].max():.1f}')
    print(f'fault{fid}: dT 2030->2060 (C): poro0 mean {t.dT_poro0[m].mean():.3f} (min {t.dT_poro0[m].min():.2f}); floor mean {t["dT_floor1e-3"][m].mean():.3f}; '
          f'difference: mean {t.d_dT[m].mean():.3f}, min {t.d_dT[m].min():.2f}, max {t.d_dT[m].max():.2f}; cells with |d_dT| > 0.5 C: {(t.d_dT[m].abs() > 0.5).sum()}')
# whole field
null = fields['poro0']['PRES'][..., 0] != 0
for n in runs:
    dP = fields[n]['PRES'][..., 1] - fields[n]['PRES'][..., 0]
    print(f'{n}: field mean dP 2030->2060 over active cells {dP[null].mean():.1f} kPa; mean P2060 {fields[n]["PRES"][..., 1][null].mean():.1f} kPa')
d_dP_field = (fields['floor1e-3']['PRES'][..., 1] - fields['poro0']['PRES'][..., 1])[null]
print(f'P2060 floor - poro0 over active cells: mean {d_dP_field.mean():.1f} kPa, 5-95 % {np.percentile(d_dP_field, 5):.1f} .. {np.percentile(d_dP_field, 95):.1f}, '
      f'fraction negative {(d_dP_field < 0).mean():.2f}')
# relation of d_dFST to d_dP and d_dT on fault1
t1 = t.copy(); t1[['i', 'j', 'k']] += 1
mm = eff.merge(t1, on=['i', 'j', 'k', 'fault_id'])
f1 = mm[mm.fault_id == 1]
print(f'\nfault1 cells with |d_dFST| > 1e-4: {len(f1)}; corr(d_dFST, d_dP) {np.corrcoef(f1.d_dFST, f1.d_dP)[0, 1]:+.2f}, '
      f'corr(d_dFST, d_dT) {np.corrcoef(f1.d_dFST, f1.d_dT)[0, 1]:+.2f}')
X = np.column_stack([f1.d_dP, f1.d_dT, np.ones(len(f1))])
coef, *_ = np.linalg.lstsq(X, f1.d_dFST, rcond=None)
pred = X @ coef
print(f'  least squares d_dFST = {coef[0]:.3e} x d_dP(kPa) + {coef[1]:.3e} x d_dT(C) + {coef[2]:.2e}; R2 {1 - ((f1.d_dFST - pred) ** 2).sum() / ((f1.d_dFST - f1.d_dFST.mean()) ** 2).sum():.2f}')
print(f'  in the same cells: dFST_poro0 vs dP_poro0 corr {np.corrcoef(f1.dFST_poro0, f1.dP_poro0)[0, 1]:+.2f}, '
      f'vs dT_poro0 {np.corrcoef(f1.dFST_poro0, f1.dT_poro0)[0, 1]:+.2f}; slope dFST/dP {np.polyfit(f1.dP_poro0, f1.dFST_poro0, 1)[0]:.3e} per kPa')
print('\nthe 8 fault1 cells with the largest I loss:')
print(f1.sort_values('d_I_contrib').head(8)[['i', 'j', 'k', 'dFST_poro0', 'dFST_floor1e-3', 'dP_poro0', 'dP_floor1e-3', 'd_dP', 'dT_poro0', 'dT_floor1e-3', 'd_dT']]
      .to_string(index=False, float_format=lambda v: f'{v:.4g}'))
