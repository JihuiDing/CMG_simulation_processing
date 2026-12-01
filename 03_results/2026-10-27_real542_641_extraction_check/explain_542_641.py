"""Read-only: (1) what makes mean porosity = 0.69 P_mean, (2) why 622 is the largest residual,
(3) why PV but not AC/PMax/AZ changes the fit to V4, and whether the horizontal variogram shows in the realizations."""
import sys, io, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from scipy.stats import spearmanr
SRC = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/02_code/src'
D = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
PP = D + 'processed/pre_properties/'
OUT = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/03_results/2026-10-27_real542_641_extraction_check/'  # needs _ctx.npz from verify_542_641.py
NI, NJ, NK = 139, 248, 23


def init():
    global S4, decompress
    sys.path.insert(0, SRC)
    from pre_CMG_format_decompress import CMG_format_decompress as decompress
    S4 = np.load(OUT + '_ctx.npz')['S4']


def one(r):
    P = decompress(PP + f'JD_GEOTHERMAL_{r}_PORO.dat').reshape(NK, NJ, NI).transpose(2, 1, 0)
    act = P > 0
    row = dict(real=r, phi_mean_all=P[act].mean())
    for k in range(NK):
        row[f'm{k+1}'] = P[:, :, k][act[:, :, k]].mean() if act[:, :, k].any() else np.nan
        row[f'n{k+1}'] = act[:, :, k].sum()
    row['phi_mean_res'] = P[:, :, 4:20][act[:, :, 4:20]].mean()
    row['frac_lt_001'] = (P[act] < 0.01).mean()
    col = P[:, :, 4:20].mean(axis=2); m = np.isfinite(S4) & (col > 0.002)
    row['corr_V4_col'] = np.corrcoef(S4[m], col[m])[0, 1]
    for k in (7, 12, 17):  # single layers 7, 12, 17
        L = P[:, :, k - 1]; mm = np.isfinite(S4) & (L > 0.002)
        row[f'corr_V4_k{k}'] = np.corrcoef(S4[mm], L[mm])[0, 1]
    # horizontal structure of the residual (layer 12 minus its fit on V4): autocorrelation by FFT on the full box
    L = P[:, :, 11]; mm = np.isfinite(S4) & (L > 0.002)
    b = np.polyfit(S4[mm], L[mm], 1); res = np.where(mm, L - np.polyval(b, np.nan_to_num(S4)), 0.0)
    res[mm] -= res[mm].mean(); w = mm.astype(float)
    F = lambda a: np.fft.fft2(a, s=(2 * NI, 2 * NJ))
    ac = np.real(np.fft.ifft2(F(res) * np.conj(F(res)))) / np.maximum(np.real(np.fft.ifft2(F(w) * np.conj(F(w)))), 1)
    ac /= ac[0, 0]
    np.save(OUT + f'_ac/{r}.npy', np.fft.fftshift(ac)[NI - 40:NI + 41, NJ - 40:NJ + 41])  # +-40 cells
    # vertical: lag-1 correlation between neighbouring reservoir layers, and std of the column mean of the residual
    R3 = P[:, :, 4:20]; a3 = (R3 > 0.002).all(axis=2) & np.isfinite(S4)
    row['vert_lag1'] = np.mean([np.corrcoef(R3[:, :, k][a3], R3[:, :, k + 1][a3])[0, 1] for k in range(15)])
    return row


if __name__ == '__main__':
    import os; os.makedirs(OUT + '_ac', exist_ok=True)
    coor = np.load(D + 'processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy')
    dx = np.diff(coor[:, 124, 11, 0]).mean(); dy = np.diff(coor[69, :, 11, 1]).mean()
    th = np.array([np.median(np.abs(np.diff(coor[60:80, 100:150, k:k + 2, 2], axis=2))) for k in range(4, 19)])
    print(f'cell dx {dx:.1f} m, dy {dy:.1f} m; reservoir layer thickness median {np.median(th):.1f} m (layers 5-20: {th.min():.1f}-{th.max():.1f})')
    lines = open(D + 'raw/from_Petrel/261027_realization_sampled_parameters.csv').read().splitlines()
    h = next(i for i, l in enumerate(lines) if l.startswith('Parameter,'))
    sp = pd.read_csv(io.StringIO('\n'.join([lines[h]] + [l for l in lines[h + 1:] if l.startswith('JD_')])), keep_default_na=False)
    sp['real'] = sp.Parameter.str.split('_').str[-1].astype(int)
    with ProcessPoolExecutor(16, initializer=init) as ex:
        df = pd.DataFrame(list(ex.map(one, range(542, 642))))
    df = df.merge(sp, on='real'); df.to_csv(OUT + 'explain_542_641.csv', index=False)

    print('\n(1) ratio to P_mean, median over 100 realizations')
    print(f"all active cells {np.median(df.phi_mean_all / df.P_mean):.3f}; reservoir layers 5-20 {np.median(df.phi_mean_res / df.P_mean):.3f}; "
          f"active cells with phi < 0.01: {df.frac_lt_001.median():.3f}")
    print(' layer:  ' + ' '.join(f'{k:5d}' for k in range(1, NK + 1)))
    print(' ratio:  ' + ' '.join(f'{np.median(df[f"m{k}"] / df.P_mean):5.2f}' for k in range(1, NK + 1)))
    print(' cells:  ' + ' '.join(f'{int(df[f"n{k}"].iloc[0]):5d}' for k in range(1, NK + 1)))

    print('\n(2) residual of phi_mean on P_mean')
    b = np.polyfit(df.P_mean, df.phi_mean_all, 1); df['resid'] = df.phi_mean_all - np.polyval(b, df.P_mean); df['z'] = df.resid / df.resid.std()
    for p in ['Temp_grad', 'P_std', 'AC', 'PV', 'PMax', 'AZ']:
        print(f'  Spearman(|resid|, {p:9s}) {spearmanr(df.resid.abs(), df[p])[0]:+.2f}   Spearman(resid, {p}) {spearmanr(df.resid, df[p])[0]:+.2f}')
    cols = ['real', 'z', 'P_mean', 'phi_mean_all', 'P_std', 'AC', 'PV', 'PMax', 'AZ']
    print(df.reindex(df.z.abs().sort_values(ascending=False).index)[cols].head(6).round(4).to_string(index=False))
    print('  percentile of 622 in each parameter:', {p: round((df[p] < df.loc[df.real == 622, p].iloc[0]).mean() * 100) for p in ['P_std', 'AC', 'PV', 'PMax']})

    print('\n(3) fit to V4: column mean vs single layers')
    for c in ['corr_V4_col', 'corr_V4_k7', 'corr_V4_k12', 'corr_V4_k17', 'vert_lag1']:
        print(f'  {c:12s} median {df[c].median():.3f} range {df[c].min():.3f}-{df[c].max():.3f}   Spearman with PV {spearmanr(df[c], df.PV)[0]:+.2f}, '
              f'AC {spearmanr(df[c], df.AC)[0]:+.2f}, PMax {spearmanr(df[c], df.PMax)[0]:+.2f}, AZ {spearmanr(df[c], df.AZ)[0]:+.2f}')

    # horizontal residual structure: correlation length along the sampled azimuth and across it
    lag = np.arange(-40, 41)
    LX, LY = np.meshgrid(lag * dx, lag * dy, indexing='ij')  # x east (i), y north (j)
    rows = []
    for r in df.real:
        ac = np.load(OUT + f'_ac/{r}.npy')
        az = np.deg2rad(df.loc[df.real == r, 'AZ'].iloc[0])  # assumed azimuth clockwise from north
        u = np.array([np.sin(az), np.cos(az)]); v = np.array([np.cos(az), -np.sin(az)])
        d = np.hypot(LX, LY)
        along = np.abs(LX * u[0] + LY * u[1]); across = np.abs(LX * v[0] + LY * v[1])
        sel_a = (across < 0.5 * max(dx, dy)) & (d > 0); sel_c = (along < 0.5 * max(dx, dy)) & (d > 0)
        # distance where the autocorrelation first drops below 1/e, along / across
        def length(sel, dist):
            o = np.argsort(dist[sel]); dd, cc = dist[sel][o], ac[sel][o]
            below = np.where(cc < np.exp(-1))[0]; return dd[below[0]] if below.size else np.nan
        La, Lc = length(sel_a, along), length(sel_c, across)
        # direction of the longest correlation (principal axis of the ac > 0.5 region), azimuth from north
        mk = ac > 0.5; xs, ys = LX[mk], LY[mk]
        cov = np.cov(np.c_[xs, ys].T); ev, evec = np.linalg.eigh(cov); e = evec[:, -1]
        rows.append(dict(real=r, L_along=La, L_across=Lc, ratio=Lc / La, dir_deg=np.rad2deg(np.arctan2(e[0], e[1])) % 180, ell=np.sqrt(ev[0] / ev[-1])))
    hs = pd.DataFrame(rows).merge(df[['real', 'AC', 'PMax', 'AZ', 'PV']], on='real'); hs.to_csv(OUT + 'explain_horizontal_542_641.csv', index=False)
    print('\n(3b) horizontal structure of the layer-12 residual (1/e correlation length)')
    print(f"  L along AZ: median {hs.L_along.median():.0f} m; Spearman with PMax {spearmanr(hs.L_along, hs.PMax, nan_policy='omit')[0]:+.2f}")
    print(f"  L across:   median {hs.L_across.median():.0f} m; Spearman with PMax*AC {spearmanr(hs.L_across, hs.PMax * hs.AC, nan_policy='omit')[0]:+.2f}")
    print(f"  across/along ratio vs AC: Spearman {spearmanr(hs.ratio, hs.AC, nan_policy='omit')[0]:+.2f}; minor/major axis of ac>0.5 vs AC {spearmanr(hs.ell, hs.AC)[0]:+.2f}")
    dd = np.abs(((hs.dir_deg - hs.AZ % 180) + 90) % 180 - 90)
    print(f"  long-axis direction vs AZ (mod 180): median |difference| {dd.median():.0f} deg (random would be 45); for AC < 0.3: {dd[hs.AC < 0.3].median():.0f} deg")
