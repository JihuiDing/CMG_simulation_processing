"""Worked example of the area-integrated dFST, I = sum over fault cells of max(dFST, 0) x fault area in the cell.
Fault area per cell: a = V / (|nx| dx + |ny| dy + |nz| dz), the mean plane area per crossed cell for a plane with unit
normal n crossing cells of size dx, dy, dz (exact on average for a plane through a regular grid)."""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path
repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params2_dat_files'
coor = np.load(repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy')
NI, NJ, NK = 139, 248, 23
fid = coor[..., 3]; mask = ~np.isnan(fid); I, J, K = np.where(mask)
dip, az = np.radians(coor[..., 4][mask]), np.radians(coor[..., 5][mask])
n = np.stack([np.sin(dip) * np.sin(az), np.sin(dip) * np.cos(az), np.cos(dip)], 1)
lin = K * NI * NJ + J * NI + I
cases = [int(c) for c in sys.argv[1].split(',')]; fst = pd.read_csv(D / '0_DGSA_select_params2_dFST_summary.csv').set_index('case')
rows = []; eps_rows = []
for c in cases:
    with h5py.File(D / f'case{c}.sr3', 'r') as f:
        sp = f['SpatialProperties']; times = sorted(k for k in sp if k.isdigit())
        ip = sp['000000/GRID/IPSTCS'][()].astype(np.int64) - 1
        pos = np.full(NI * NJ * NK, -1); pos[ip] = np.arange(len(ip)); idx = pos[lin]; act = idx >= 0
        bs = sp['000000/GRID/BLOCKSIZE'][()]
        if c == cases[0]: print('step 0: BLOCKSIZE shape', bs.shape, '(all cells, i fastest)')
        size = bs.reshape(-1, 3)[lin] if bs.size == 3 * NI * NJ * NK else bs.reshape(-1, 3)[idx]
        dx, dy, dz = size[:, 0], size[:, 1], size[:, 2]
        a = dx * dy * dz / (np.abs(n[:, 0]) * dx + np.abs(n[:, 1]) * dy + np.abs(n[:, 2]) * dz)        # step 1: fault area per cell (m2)
        F = []
        for tk in (times[0], times[-1]):                                                               # step 2: FST at start and end
            g = sp[tk]; get = lambda q: g[q][()][idx[act]].astype(float)
            vmax = np.stack([get('MXSTRDIRX'), get('MXSTRDIRY'), get('MXSTRDIRZ')], 1); vmin = np.stack([get('MNSTRDIRX'), get('MNSTRDIRY'), get('MNSTRDIRZ')], 1)
            vint = np.cross(vmax, vmin); vint /= np.linalg.norm(vint, axis=1, keepdims=True)
            St = (get('STRESMXP')[:, None, None] * vmax[:, :, None] * vmax[:, None, :] + get('STRESINT')[:, None, None] * vint[:, :, None] * vint[:, None, :]
                  + get('STRESMNP')[:, None, None] * vmin[:, :, None] * vmin[:, None, :])
            nn = n[act]; tr = np.einsum('cab,cb->ca', St, nn); sn = (tr * nn).sum(1); tau = np.linalg.norm(tr - sn[:, None] * nn, axis=1)
            F.append(np.where(sn > 0, tau / sn, np.nan))
    d = F[1] - F[0]                                                                                     # step 3: dFST per cell
    dpos = np.where(d > 1e-4, d, 0.0)                                                                   # step 4: increases above the noise floor
    k = K[act] + 1; fl = fid[mask][act]; aa = a[act]
    for f_ in (0, 1):
        m = fl == f_; inner = m & (k > 1) & (k < 23)
        for eps in (1e-5, 1e-4, 1e-3, 1e-2):
            dp = np.where(d > eps, d, 0.0); A = aa[inner & (dp > 0)].sum(); Ie = np.nansum(dp[inner] * aa[inner])
            eps_rows.append(dict(case=c, layout=fst.loc[c, 'layout_id'], fault=f_, eps=eps, I_km2=Ie / 1e6, loaded_km2=A / 1e6, I_over_loaded=Ie / A if A > 0 else np.nan))
        Iall = np.nansum(dpos[m] * aa[m]); Iin = np.nansum(dpos[inner] * aa[inner])                     # step 5: I = sum dFST+ x a
        rows.append(dict(case=c, layout=fst.loc[c, 'layout_id'], fault=f_, fault_area_km2=aa[m].sum() / 1e6, area_share_k1=aa[m & (k == 1)].sum() / aa[m].sum(),
                         area_share_k23=aa[m & (k == 23)].sum() / aa[m].sum(), max_dFST_all=np.nanmax(d[m]), max_dFST_inner=np.nanmax(d[inner]),
                         I_all_km2=Iall / 1e6, I_inner_km2=Iin / 1e6, I_share_k1=np.nansum((dpos * aa)[m & (k == 1)]) / Iall, I_share_k23=np.nansum((dpos * aa)[m & (k == 23)]) / Iall,
                         loaded_area_km2=aa[m & (dpos > 0)].sum() / 1e6, mean_dFST_loaded=Iall / max(aa[m & (dpos > 0)].sum(), 1)))
    print('done', c, flush=True)
z = pd.DataFrame(rows); z.to_csv(sys.argv[2], index=False)
e = pd.DataFrame(eps_rows); e.to_csv(sys.argv[2].replace('.csv', '_noise_floor.csv'), index=False)
print(e.pivot_table(index=['case', 'layout', 'fault'], columns='eps', values=['I_km2', 'loaded_km2', 'I_over_loaded']).round(4).to_string())

