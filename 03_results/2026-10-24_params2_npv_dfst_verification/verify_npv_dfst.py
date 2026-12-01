"""Independent checks of the NPV and dFST results of DGSA_select_params2 (own implementations, not the project functions)."""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path
from datetime import date

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params2_dat_files'
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
npv = pd.read_csv(D / '0_DGSA_select_params2_npv_summary.csv')
fst = pd.read_csv(D / '0_DGSA_select_params2_dFST_summary.csv')
chk = pd.read_csv(D / '0_DGSA_select_params2_sim_check_summary.csv'); chk['n'] = chk.case.str[4:].astype(int)
rng = np.random.default_rng(3)


def h5(path):
    for k in range(5):
        try:
            return h5py.File(path, 'r')
        except OSError:
            time.sleep(2)
    raise


def days_of(d8):          # 20300101.5 -> days since 2030-01-01
    d = int(d8); frac = d8 - d
    return (date(d // 10000, d // 100 % 100, d % 100) - date(2030, 1, 1)).days + frac


# ---------------------------------------------------------------- 1. which cases have an NPV / dFST
use = set(chk.loc[chk.use_case == 'y', 'n'])
print('1. NPV present exactly for the usable cases:', set(npv.loc[npv.npv_usd.notna(), 'case']) == use,
      '| dFST present exactly for the usable cases:', set(fst.loc[fst.max_dFST.notna(), 'case']) == use)

# ---------------------------------------------------------------- 2. profiles against the raw sr3 (12 cases)
sample = sorted(rng.choice(sorted(use), 12, replace=False).tolist() + [687, 2])
year_days = np.array([(date(y, 1, 1) - date(2030, 1, 1)).days for y in range(2030, 2061)], float)
rows = []
for c in sample:
    with h5(D / f'case{c}.sr3') as f:
        mtt = f['General/MasterTimeTable'][()]
        sg = f['TimeSeries/SPECIAL HISTORY']; lab = [v.decode().strip() for v in sg['Variables'][()]]
        E = sg['Data'][:, :, 0]; te = np.array([days_of(x) for x in mtt['Date'][sg['Timesteps'][()]]])
        w = f['TimeSeries/WELLS']; var = [v.decode().strip() for v in w['Variables'][()]]; names = [o.decode().strip() for o in w['Origins'][()]]
        W = w['Data'][:, var.index('WATVOLSC'), :]; tw = np.array([days_of(x) for x in mtt['Date'][w['Timesteps'][()]]])
    pro_E = E[:, [lab.index(f'ENERGY Cum PRO{k}') for k in (1, 2, 3)]].sum(1)
    inj_E = E[:, [lab.index(f'ENERGY Cum INJ{k}') for k in (1, 2, 3)]].sum(1)
    pro_W = W[:, [names.index(f'PRO{k}') for k in (1, 2, 3)]].sum(1)
    yE_pro = np.interp(year_days, te, np.abs(pro_E)); yE_inj = np.interp(year_days, te, np.abs(inj_E)); yW = np.interp(year_days, tw, np.abs(pro_W))
    p = pd.read_csv(D / f'0_DGSA_select_params2_energy_water_csv/case{c}_energy_water.csv')
    scale = p.pro_energy_PJ.iloc[-1] / (yE_pro[-1] - yE_pro[0])
    rows.append(dict(case=c, unit_factor=scale,
                     max_rel_err_pro_E=np.max(np.abs((yE_pro - yE_pro[0]) * scale - p.pro_energy_PJ) / max(p.pro_energy_PJ.iloc[-1], 1e-12)),
                     max_rel_err_inj_E=np.max(np.abs((yE_inj - yE_inj[0]) * scale - p.inj_energy_PJ) / max(p.inj_energy_PJ.iloc[-1], 1e-12)),
                     max_rel_err_water=np.max(np.abs((yW - yW[0]) - p.pro_water_m3) / max(p.pro_water_m3.iloc[-1], 1e-12))))
r = pd.DataFrame(rows); r.to_csv(out / 'profile_vs_sr3.csv', index=False)
print('\n2. profiles vs raw sr3 (cumulative per year, 14 cases): unit factor raw -> PJ',
      f"{r.unit_factor.min():.4e}-{r.unit_factor.max():.4e}; max relative error energy prod {r.max_rel_err_pro_E.max():.2e}, inj {r.max_rel_err_inj_E.max():.2e}, water {r.max_rel_err_water.max():.2e}")

# ---------------------------------------------------------------- 3. NPV recomputed from the profiles, all usable cases
price, disc, kwh_per_PJ = 0.04, 0.0686, 1e15 / 3.6e6
fac, n_wells, fixed, water_cost, om = 90e6, 6, 200_000.0, 0.22, 0.06
res = []
for c in sorted(use):
    p = pd.read_csv(D / f'0_DGSA_select_params2_energy_water_csv/case{c}_energy_water.csv')
    net = np.diff(p.pro_energy_PJ - p.inj_energy_PJ); water = np.diff(p.pro_water_m3); t = np.arange(1, len(net) + 1)
    cash = net * kwh_per_PJ * price - (n_wells * fixed + water * water_cost + om * fac)
    s = npv.loc[npv.case == c].iloc[0]
    capex = 2500.0 * s.total_well_length_m + fac
    res.append(dict(case=c, layout=s.layout_id, npv_indep=-capex + np.sum(cash * (1 + disc) ** -t), npv_summary=s.npv_usd,
                    energy_indep=net.sum(), energy_summary=s.net_energy_PJ, capex_summary=s.capex_total_usd, capex_indep=capex))
q = pd.DataFrame(res); q['d_npv'] = q.npv_indep - q.npv_summary
q.to_csv(out / 'npv_recomputed.csv', index=False)
print(f"\n3. NPV recomputed for {len(q)} cases: max |difference| {q.d_npv.abs().max():.3f} $; energy max |diff| {(q.energy_indep - q.energy_summary).abs().max():.2e} PJ;",
      f"CAPEX = 2,500 $/m x well length + 90 MM$: {np.allclose(q.capex_indep, q.capex_summary)}")
print('   well length per layout (m):', npv.groupby('layout_id').total_well_length_m.agg(['min', 'max']).round(1).to_dict('index'))

# ---------------------------------------------------------------- 4. dFST: settings and ranges
v = fst.dropna(subset=['max_dFST'])
print(f"\n4. dFST csv: {len(fst)} rows, {len(v)} with values; settings {v[['start_date', 'end_date_used']].drop_duplicates().values.tolist()}, k_range {v.k_range.fillna('all').unique().tolist()}")
print(f"   max dFST {v.max_dFST.min():.4f}-{v.max_dFST.max():.4f}; max FST {v.max_FST.min():.3f}-{v.max_FST.max():.3f}; any negative dFST: {(v.max_dFST < 0).any()};",
      f"tensile cells: {int(v[[c for c in v.columns if c.endswith('n_tensile_cells')]].to_numpy().sum())}")

# ---------------------------------------------------------------- 5. dFST recomputed independently (6 cases)
coor = np.load(repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy')
fid = coor[..., 3]; mask = ~np.isnan(fid); I, J, K = np.where(mask)
dip, az = np.radians(coor[..., 4][mask]), np.radians(coor[..., 5][mask])
nrm = np.stack([np.sin(dip) * np.sin(az), np.sin(dip) * np.cos(az), np.cos(dip)], 1)
lin = K * (139 * 248) + J * 139 + I            # natural (CMG) order: i fastest
rows = []
for c in sorted(rng.choice(sorted(use), 6, replace=False).tolist()):
    with h5(D / f'case{c}.sr3') as f:
        sp = f['SpatialProperties']; times = sorted(k for k in sp if k.isdigit())
        ip = sp['000000/GRID/IPSTCS'][()].astype(np.int64) - 1
        pos = np.full(139 * 248 * 23, -1); pos[ip] = np.arange(len(ip))
        idx = pos[lin]; act = idx >= 0
        fst_t = []
        for tk in (times[0], times[-1]):
            g = sp[tk]; get = lambda n: g[n][()][idx[act]].astype(float)
            vmax = np.stack([get('MXSTRDIRX'), get('MXSTRDIRY'), get('MXSTRDIRZ')], 1)
            vmin = np.stack([get('MNSTRDIRX'), get('MNSTRDIRY'), get('MNSTRDIRZ')], 1)
            vint = np.cross(vmax, vmin); vint /= np.linalg.norm(vint, axis=1, keepdims=True)
            S = (get('STRESMXP')[:, None, None] * vmax[:, :, None] * vmax[:, None, :] + get('STRESINT')[:, None, None] * vint[:, :, None] * vint[:, None, :]
                 + get('STRESMNP')[:, None, None] * vmin[:, :, None] * vmin[:, None, :])
            n = nrm[act]; tr = np.einsum('cab,cb->ca', S, n); sn = (tr * n).sum(1); tau = np.linalg.norm(tr - sn[:, None] * n, axis=1)
            fst_t.append(np.where(sn > 0, tau / sn, np.nan))
    d = fst_t[1] - fst_t[0]; F = fid[mask][act]
    s = fst.loc[fst.case == c].iloc[0]
    row = dict(case=c)
    for f_ in (0, 1):
        m = F == f_; k = np.nanargmax(np.where(m, d, -np.inf))
        row[f'fault{f_}_dFST_indep'] = d[k]; row[f'fault{f_}_dFST_csv'] = s[f'fault{f_}_max_dFST']
        row[f'fault{f_}_ijk_indep'] = f'{I[act][k] + 1}-{J[act][k] + 1}-{K[act][k] + 1}'; row[f'fault{f_}_ijk_csv'] = s[f'fault{f_}_dFST_ijk']
        row[f'fault{f_}_FST_indep'] = np.nanmax(np.where(m[:, None], np.stack(fst_t, 1), np.nan)); row[f'fault{f_}_FST_csv'] = s[f'fault{f_}_max_FST']
    rows.append(row)
z = pd.DataFrame(rows); z.to_csv(out / 'dfst_recomputed.csv', index=False)
pd.set_option('display.width', 250)
print('\n5. dFST recomputed independently (6 cases):')
print(z.round(5).to_string(index=False))
dd = max(np.abs(z[f'fault{f_}_dFST_indep'] - z[f'fault{f_}_dFST_csv']).max() for f_ in (0, 1))
df_ = max(np.abs(z[f'fault{f_}_FST_indep'] - z[f'fault{f_}_FST_csv']).max() for f_ in (0, 1))
same = all((z[f'fault{f_}_ijk_indep'] == z[f'fault{f_}_ijk_csv']).all() for f_ in (0, 1))
print(f'   max |difference|: dFST {dd:.2e}, FST {df_:.2e}; same cell of the maximum: {same}')
