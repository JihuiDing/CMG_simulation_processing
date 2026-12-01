"""Copy of ../2026-10-27_real542_641_extraction_check/verify_542_641.py for realizations 742-841 (2026-11-02), plus:
an optional floor (third argument, e.g. 1e-3: the expected PORO is the GSG porosity floored as in pre2 step 1b), the active-cell porosity tail of the written PORO (cells < 1e-3 = the 2026-10-28 extraction floor, = 0, < 1e-7) and of
the GSG, and, for realizations with a FINIT, PORO/PERMX of the FINIT against the GSG (active cells).

Read-only verification of the extracted property files of a range of realizations against their GSG sources.
Per realization: strict parse of each .dat (no NUL bytes, only N*value / value tokens, exactly ni*nj*nk values),
equality with the GSG values placed by ACTID (with the CMG j reversal), inactive cells 0, TEMP linear in depth,
and the correlation of the reservoir porosity map with the V4 and original trend maps."""
import os, re, sys, time, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
SRC = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/02_code/src'
sys.path.insert(0, SRC)
R = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/'
D = R + '01_data/geothermal_Vienna/'
RAW = D + 'raw/pre_Petrel_realizations/'
PP = D + 'processed/pre_properties/'
OUT = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/03_results/2026-11-02_real742_841_extraction_check/'
SHAPE = (139, 248, 23)
NCELL = int(np.prod(SHAPE))
GSG = {'PORO': 'POROSITY', 'PERMX': 'PERM_I', 'TEMP': 'TEMPERATURE'}
FLOOR = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0  # 0: expect the unfloored GSG porosity (first extraction, 2026-10-29)
TOKEN = re.compile(rb'(?:(\d+)\*)?([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)')


def strict_parse(path):
    data = open(path, 'rb').read()
    if b'\x00' in data:
        raise ValueError(f'NUL bytes at {data.index(b"\x00")}')
    vals = []
    for tok in data.split():
        m = TOKEN.fullmatch(tok)
        if not m:
            raise ValueError(f'bad token {tok[:40]!r}')
        v = float(m.group(2))
        vals.extend([v] * int(m.group(1)) if m.group(1) else [v])
    if len(vals) != NCELL:
        raise ValueError(f'{len(vals)} values, expected {NCELL}')
    return np.array(vals), len(data)


def init():
    global actid, S0, S4, depth_file, read_gsg, generate_full_properties, extract_properties_from_finit, floor_active_porosity
    sys.path.insert(0, SRC)
    from pre_extract_properties_from_gsg import read_gsg
    from pre_generate_full_properties import generate_full_properties
    from pre_extract_properties_from_finit import extract_properties_from_finit
    from pre_floor_porosity import floor_active_porosity
    z = np.load(OUT + '_ctx.npz')
    actid, S0, S4, depth_file = z['actid'], z['S0'], z['S4'], z['depth_file']


def check(r):
    name = f'JD_GEOTHERMAL_{r}'
    row = dict(real=r)
    try:
        g = {k: read_gsg(f'{RAW}{name}/{name}_{v}.GSG', expected_count=len(actid)) for k, v in GSG.items()}
        g['ACTID'] = actid.copy()
        g_raw_poro = g['PORO'].copy()
        if FLOOR:  # expected file = GSG porosity floored as in pre2 step 1b
            g['PORO'], row['n_floored_expected'] = floor_active_porosity(g['PORO'], FLOOR)
        exp = generate_full_properties(g, list(GSG), SHAPE, is_save=False, reverse_j=True)
        act_file = np.zeros(NCELL, bool); act_file[actid - 1] = True
        act_file = generate_full_properties({'ACTID': actid, 'A': act_file[actid - 1].astype(float)}, ['A'], SHAPE, is_save=False, reverse_j=True)['A'] > 0
        for k in GSG:
            got, nbytes = strict_parse(f'{PP}{name}_{k}.dat')
            e = exp[k]
            d = np.abs(got - e)
            row[f'{k}_bytes'] = nbytes
            row[f'{k}_maxabs'] = d.max()
            row[f'{k}_maxrel'] = (d[e != 0] / np.abs(e[e != 0])).max()
            row[f'{k}_n_inactive_nonzero'] = int((got[~act_file] != 0).sum())
            row[f'{k}_n_active_le0'] = int((got[act_file] <= 0).sum())
            row[f'{k}_min'], row[f'{k}_max'], row[f'{k}_mean_active'] = got[act_file].min(), got.max(), got[act_file].mean()
            if k == 'PORO':
                pa, ga = got[act_file], g_raw_poro
                row['PORO_n_active_lt_1e-3'] = int((pa < 1e-3).sum())
                row['PORO_n_active_eq_0'] = int((pa == 0).sum())
                row['PORO_n_active_lt_1e-7'] = int((pa < 1e-7).sum())
                row['GSG_PORO_n_lt_1e-3'] = int((ga < 1e-3).sum())
                row['GSG_PORO_min'] = ga.min()
                P = got.reshape(SHAPE[2], SHAPE[1], SHAPE[0]).transpose(2, 1, 0)
                col = P[:, :, 4:20].mean(axis=2); m = np.isfinite(S0) & np.isfinite(S4) & (col > 0.002)
                row['corr_V4'] = np.corrcoef(S4[m], col[m])[0, 1]; row['corr_orig'] = np.corrcoef(S0[m], col[m])[0, 1]
            if k == 'PERMX':
                K = got
            if k == 'TEMP':
                t, z = got[act_file], depth_file[act_file]
                a, b = np.polyfit(z, t, 1)
                row['Temp_grad_C_per_km'], row['T_intercept'], row['T_maxresid'] = a * 1000, b, np.abs(t - (a * z + b)).max()
        mk = act_file & (K > 0)
        row['logk_slope'], row['logk_icpt'] = np.polyfit(exp['PORO'][mk], np.log10(K[mk]), 1)
        fin = f'{RAW}{name}/{name}.FINIT'
        row['FINIT_error'] = ''
        if os.path.exists(fin):
            try:  # a FINIT read over Z: can fail (FACTS); that is not an error of the extracted files
                f = extract_properties_from_finit(fin, ['PORO', 'PERMX'])
                for k in ('PORO', 'PERMX'):
                    e = g_raw_poro if k == 'PORO' else g[k]; d = np.abs(f[k] - e)
                    row[f'FINIT_{k}_maxrel'] = (d[e != 0] / np.abs(e[e != 0])).max()
                    row[f'FINIT_{k}_maxabs'] = d.max()
            except Exception as ex:
                row['FINIT_error'] = f'{type(ex).__name__}: {ex}'
        row['has_FINIT'] = os.path.exists(fin)
        row['error'] = ''
    except Exception as ex:
        row['error'] = f'{type(ex).__name__}: {ex}'
    return row


if __name__ == '__main__':
    from scipy.interpolate import RegularGridInterpolator
    from pre_extract_properties_from_finit import extract_properties_from_finit
    FIRST, LAST = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (742, 841)  # usage: python verify_742_841.py [first last [floor]]
    t0 = time.time()
    actid = extract_properties_from_finit(RAW + 'JD_GEOTHERMAL_112/JD_GEOTHERMAL_112.FINIT', ['ACTID'])['ACTID'].astype(np.int64)
    # ACTID of the first and last realization of the range (need a FINIT), must equal 112's
    for r in (FIRST, LAST):
        a = extract_properties_from_finit(RAW + f'JD_GEOTHERMAL_{r}/JD_GEOTHERMAL_{r}.FINIT', ['ACTID'])['ACTID'].astype(np.int64)
        print(f'ACTID {r} equals 112: {np.array_equal(a, actid)}  (n {a.size})')
    print(f'ACTID read in {time.time() - t0:.0f} s')
    # trend maps on the grid (as in check_542_vs_v4.py)
    lines = open(D + 'raw/from_Petrel/261026_porosity_trend_map/261026_surface_JD_Output').read().split('\n')
    hdr = lines[:4]; ny = int(hdr[0].split()[1]); nx = int(hdr[2].split()[0])
    xmin, _, ymin, _ = map(float, hdr[1].split()); dx, dy = map(float, hdr[0].split()[2:4])
    Z0 = np.array(' '.join(lines[4:]).split(), float).reshape(ny, nx); Z0[Z0 >= 9999900.0] = np.nan
    sx, sy = xmin + dx * np.arange(nx), ymin + dy * np.arange(ny)
    pts = np.loadtxt(R + '03_results/2026-10-26_surface_tradeoff/261026_surface_V4_asymmetric_damage_zones_points')
    T4 = np.full_like(Z0, np.nan); T4[np.rint((pts[:, 1] - sy[0]) / dy).astype(int), np.rint((pts[:, 0] - sx[0]) / dx).astype(int)] = pts[:, 2]
    coor = np.load(D + 'processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy')
    X, Y = coor[:, :, 9, 0], coor[:, :, 9, 1]; q = np.stack([Y.ravel(), X.ravel()], 1)
    S0 = RegularGridInterpolator((sy, sx), -Z0, bounds_error=False, fill_value=np.nan)(q).reshape(X.shape)
    S4 = RegularGridInterpolator((sy, sx), T4, bounds_error=False, fill_value=np.nan)(q).reshape(X.shape)
    Zc = coor[..., 2]; depth = np.abs(Zc)  # (i, j, k) -> file order k, j, i
    depth_file = depth.transpose(2, 1, 0).ravel()
    np.savez(OUT + '_ctx.npz', actid=actid, S0=S0, S4=S4, depth_file=depth_file)
    t0 = time.time()
    with ProcessPoolExecutor(16, initializer=init) as ex:
        rows = list(ex.map(check, range(FIRST, LAST + 1)))
    df = pd.DataFrame(rows); df.to_csv(OUT + f'verify_{FIRST}_{LAST}' + (f'_floor{FLOOR:g}' if FLOOR else '') + '.csv', index=False)
    print(f'checked {len(df)} realizations in {time.time() - t0:.0f} s; errors: {(df.error != "").sum()}')
    print(df[df.error != ''][['real', 'error']].to_string())
    ok = df[df.error == '']
    cols = [c for c in df.columns if c.endswith(('_maxabs', '_maxrel', '_n_inactive_nonzero', '_n_active_le0'))]
    print(ok[cols].max().to_string())
    print(ok[['corr_V4', 'corr_orig', 'Temp_grad_C_per_km', 'T_intercept', 'T_maxresid', 'logk_slope', 'logk_icpt',
              'PORO_mean_active', 'PORO_max', 'PERMX_min', 'PERMX_max', 'TEMP_min', 'TEMP_max']].describe().round(4).to_string())
    tail = ['PORO_n_active_lt_1e-3', 'PORO_n_active_eq_0', 'PORO_n_active_lt_1e-7', 'GSG_PORO_n_lt_1e-3']
    print('active-cell porosity tail (realizations with any cell < 1e-3):')
    print(ok[ok['PORO_n_active_lt_1e-3'] > 0][['real'] + tail + ['GSG_PORO_min']].to_string(index=False))
    if FLOOR:
        print(f'floor {FLOOR:g}: expected floored cells {int(ok.n_floored_expected.sum())} in {int((ok.n_floored_expected > 0).sum())} realizations; '
              f'written PORO below the floor: {int(ok["PORO_n_active_lt_1e-3"].sum())} cells')
    print('FINIT vs GSG:', ok[[c for c in ok.columns if c.startswith('FINIT_') and c != 'FINIT_error']].max().to_string(), 'realizations with FINIT', int(ok.has_FINIT.sum()), '; FINIT read errors:', ok.loc[ok.FINIT_error != '', ['real', 'FINIT_error']].to_dict('records'))
    print('lowest corr_V4:', ok.nsmallest(5, 'corr_V4')[['real', 'corr_V4', 'corr_orig', 'PORO_mean_active']].to_string(index=False))
