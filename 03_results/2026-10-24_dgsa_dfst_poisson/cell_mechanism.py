"""At the max-dFST cell of each case: pressure, temperature and stress changes, split of dFST into shear and normal parts."""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path
repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing'); out = Path(sys.argv[1])
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params2_dat_files'
fst = pd.read_csv(D / '0_DGSA_select_params2_dFST_summary.csv').dropna(subset=['max_dFST'])
coor = np.load(repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy')
rng = np.random.default_rng(1)
pick = pd.concat([g.sample(12, random_state=1) for _, g in fst.groupby('layout_id')])


def h5(p):
    for _ in range(5):
        try: return h5py.File(p, 'r')
        except OSError: time.sleep(2)
    raise


def tensor(g, i):
    v = lambda n: float(g[n][i])
    vmax = np.array([v('MXSTRDIRX'), v('MXSTRDIRY'), v('MXSTRDIRZ')]); vmin = np.array([v('MNSTRDIRX'), v('MNSTRDIRY'), v('MNSTRDIRZ')])
    vint = np.cross(vmax, vmin); vint /= np.linalg.norm(vint)
    return v('STRESMXP') * np.outer(vmax, vmax) + v('STRESINT') * np.outer(vint, vint) + v('STRESMNP') * np.outer(vmin, vmin)


rows = []
for _, r in pick.iterrows():
    col = 'fault1' if r.fault1_max_dFST >= r.fault0_max_dFST else 'fault0'
    I, J, K = (int(x) for x in r[f'{col}_dFST_ijk'].split('-'))
    dip, az = np.radians(coor[I - 1, J - 1, K - 1, 4]), np.radians(coor[I - 1, J - 1, K - 1, 5])
    n = np.array([np.sin(dip) * np.sin(az), np.sin(dip) * np.cos(az), np.cos(dip)])
    with h5(D / f'case{int(r.case)}.sr3') as f:
        sp = f['SpatialProperties']; times = sorted(k for k in sp if k.isdigit())
        ip = sp['000000/GRID/IPSTCS'][()].astype(np.int64) - 1
        lin = (K - 1) * 139 * 248 + (J - 1) * 139 + (I - 1); idx = int(np.where(ip == lin)[0][0])
        vals = []
        for tk in (times[0], times[-1]):
            g = sp[tk]; St = tensor(g, idx); tr = St @ n; sn = tr @ n; tau = np.linalg.norm(tr - sn * n)
            vals.append(dict(p=float(g['PRES'][idx]), T=float(g['TEMP'][idx]), sn=sn, tau=tau, sh=(St[0, 0] + St[1, 1]) / 2, sv=St[2, 2]))
    a, b = vals
    fst0 = a['tau'] / a['sn']
    rows.append(dict(case=int(r.case), layout=r.layout_id, PR=r.PR, E=r.E_kPa, beta=r['THEXPCOEF_1/C'], dFST=b['tau'] / b['sn'] - fst0, fault=col, ijk=r[f'{col}_dFST_ijk'],
                     dip=np.degrees(dip), dp_MPa=(b['p'] - a['p']) / 1e3, dT=b['T'] - a['T'],
                     dsh_MPa=(b['sh'] - a['sh']) / 1e3, dsv_MPa=(b['sv'] - a['sv']) / 1e3, dsn_MPa=(b['sn'] - a['sn']) / 1e3, dtau_MPa=(b['tau'] - a['tau']) / 1e3,
                     dFST_from_tau=(b['tau'] - a['tau']) / a['sn'], dFST_from_sn=-fst0 * (b['sn'] - a['sn']) / a['sn']))
    print(rows[-1]['case'], rows[-1]['layout'], flush=True)
z = pd.DataFrame(rows); z['k_nu'] = z.PR / (1 - z.PR)
z.to_csv(out / 'max_dfst_cell_changes.csv', index=False)
pd.set_option('display.width', 250)
print(z.drop(columns=['E']).round(4).to_string(index=False))
