"""Area-integrated dFST for every usable params2 run (start and end grid output), with resume.
Per fault f: I_f = sum over fault cells in layers 2-22 of max(dFST, 0) x a (dFST <= 1e-4 set to 0), a = V / (|nx| dx + |ny| dy + |nz| dz).
Also: I with all layers, loaded area, max dFST in layers 2-22."""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path
repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params2_dat_files'
out = Path(sys.argv[1]); EPS = 1e-4
coor = np.load(repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy')
NI, NJ, NK = 139, 248, 23
fid = coor[..., 3]; mask = ~np.isnan(fid); I, J, K = np.where(mask)
dip, az = np.radians(coor[..., 4][mask]), np.radians(coor[..., 5][mask])
n = np.stack([np.sin(dip) * np.sin(az), np.sin(dip) * np.cos(az), np.cos(dip)], 1)
lin = K * NI * NJ + J * NI + I; F = fid[mask].astype(int); kk = K + 1
chk = pd.read_csv(D / '0_DGSA_select_params2_sim_check_summary.csv'); use = sorted(int(c[4:]) for c in chk.loc[chk.use_case == 'y', 'case'])
done = pd.read_csv(out) if out.exists() else pd.DataFrame(columns=['case'])
todo = [c for c in use if c not in set(done.case)]
print(f'{len(use)} usable runs, {len(todo)} to compute', flush=True)


def one(c):
    with h5py.File(D / f'case{c}.sr3', 'r') as f:
        sp = f['SpatialProperties']; times = sorted(k for k in sp if k.isdigit())
        assert len(times) >= 2
        ip = sp['000000/GRID/IPSTCS'][()].astype(np.int64) - 1
        pos = np.full(NI * NJ * NK, -1); pos[ip] = np.arange(len(ip)); idx = pos[lin]; act = idx >= 0
        size = sp['000000/GRID/BLOCKSIZE'][()].reshape(-1, 3)[lin]
        Fst = []
        for tk in (times[0], times[-1]):
            g = sp[tk]; get = lambda q: g[q][()][idx[act]].astype(float)
            vmax = np.stack([get('MXSTRDIRX'), get('MXSTRDIRY'), get('MXSTRDIRZ')], 1); vmin = np.stack([get('MNSTRDIRX'), get('MNSTRDIRY'), get('MNSTRDIRZ')], 1)
            vint = np.cross(vmax, vmin); vint /= np.linalg.norm(vint, axis=1, keepdims=True)
            St = (get('STRESMXP')[:, None, None] * vmax[:, :, None] * vmax[:, None, :] + get('STRESINT')[:, None, None] * vint[:, :, None] * vint[:, None, :]
                  + get('STRESMNP')[:, None, None] * vmin[:, :, None] * vmin[:, None, :])
            nn = n[act]; tr = np.einsum('cab,cb->ca', St, nn); sn = (tr * nn).sum(1); tau = np.linalg.norm(tr - sn[:, None] * nn, axis=1)
            Fst.append(np.where(sn > 0, tau / sn, np.nan))
    dx, dy, dz = size[act, 0], size[act, 1], size[act, 2]; nn = n[act]
    a = dx * dy * dz / (np.abs(nn[:, 0]) * dx + np.abs(nn[:, 1]) * dy + np.abs(nn[:, 2]) * dz)
    d = Fst[1] - Fst[0]; dp = np.where(d > EPS, d, 0.0); fl = F[act]; k = kk[act]; inner = (k > 1) & (k < 23)
    row = {'case': c, 'end_time_key': times[-1]}
    for f_ in (0, 1):
        m = fl == f_; mi = m & inner
        row.update({f'I{f_}_km2': np.nansum(dp[mi] * a[mi]) / 1e6, f'I{f_}_all_layers_km2': np.nansum(dp[m] * a[m]) / 1e6,
                    f'loaded{f_}_km2': a[mi & (dp > 0)].sum() / 1e6, f'max_dFST{f_}_k2_22': np.nanmax(d[mi]), f'area{f_}_k2_22_km2': a[mi].sum() / 1e6})
    row['I_sum_km2'] = row['I0_km2'] + row['I1_km2']
    return row


rows, t0 = [], time.time()
for i, c in enumerate(todo, 1):
    for attempt in range(4):
        try:
            rows.append(one(c)); break
        except Exception as e:
            err = f'{type(e).__name__}: {e}'; time.sleep(3)
    else:
        print(f'case{c} failed: {err}', flush=True)
    if i % 50 == 0 or i == len(todo):
        pd.concat([done, pd.DataFrame(rows)]).sort_values('case').to_csv(out, index=False)
        print(f'{i}/{len(todo)} done, {time.time() - t0:.0f} s', flush=True)
