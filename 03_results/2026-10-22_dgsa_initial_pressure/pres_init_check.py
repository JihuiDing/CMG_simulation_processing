"""Why does PRES_init rank high in DGSA? Headroom of the injectors under the 30 MPa BHP cap."""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, rankdata

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files'
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
t = pd.read_csv(D / '0_DGSA_select_params_DGSA_params_responses.csv')
cl = pd.read_csv(D / '0_DGSA_select_params_case_list.csv')
NI, NJ, NK = 139, 248, 23
inj = [(49, 78), (54, 87), (56, 71)]                 # same injectors in S03/S04
inj_S01 = [(66, 110), (69, 92), (73, 80)]            # S01/S02 injectors

print('PRES_init_kPa range:', t.PRES_init_kPa.min(), '-', t.PRES_init_kPa.max(),
      f"(spread {t.PRES_init_kPa.max() - t.PRES_init_kPa.min():.0f} kPa)")

# 1. initial pressure at the injector perforations (layers 5-20) from the sr3, for parameter sets spanning PRES_init
pick = t.sort_values('PRES_init_kPa').param_id.iloc[np.linspace(0, len(t) - 1, 12).astype(int)].tolist()
rows = []
for pid in pick:
    for lay, wells in (('S01', inj_S01), ('S03', inj)):
        case = int(cl.loc[(cl.param_id == pid) & (cl.layout_id == lay), 'case'].item())
        for attempt in range(4):
            try:
                with h5py.File(D / f'case{case}.sr3', 'r') as f:
                    g = f['SpatialProperties/000000']
                    ip = g['GRID/IPSTCS'][()].astype(int) - 1
                    p = g['PRES'][()]
                    w = f['TimeSeries/WELLS']
                    var = [v.decode().strip() for v in w['Variables'][()]]; names = [o.decode().strip() for o in w['Origins'][()]]
                    data = w['Data'][()]
                break
            except Exception as e:
                time.sleep(3)
        full = np.full(NI * NJ * NK, np.nan); full[ip] = p; full = full.reshape(NK, NJ, NI)
        q = data[:, var.index('WATRATSC'), :]
        for k, (i, j) in enumerate(wells, 1):
            col = full[4:20, j - 1, i - 1]
            rows.append(dict(param_id=pid, layout=lay, case=case, PRES_init_kPa=t.loc[t.param_id == pid, 'PRES_init_kPa'].item(),
                             well=f'INJ{k}', p_top_kPa=np.nanmin(col), p_bottom_kPa=np.nanmax(col),
                             headroom_top_kPa=30000 - np.nanmin(col),
                             mean_rate_m3d=q[1:, names.index(f'INJ{k}')].mean()))
h = pd.DataFrame(rows); h.to_csv(out / 'injector_headroom.csv', index=False)
print('\nInitial pressure at the injector perforations and headroom to the 30 MPa BHP cap (12 sets spanning PRES_init):')
print(h.groupby(['layout', 'well']).agg(p_top=('p_top_kPa', 'mean'), p_bottom=('p_bottom_kPa', 'mean'),
      headroom_min=('headroom_top_kPa', 'min'), headroom_max=('headroom_top_kPa', 'max'),
      rate_mean=('mean_rate_m3d', 'mean')).round(0).to_string())
for (lay, w), g in h.groupby(['layout', 'well']):
    print(f'  {lay} {w}: d(headroom)/d(PRES_init) = {np.polyfit(g.PRES_init_kPa, g.headroom_top_kPa, 1)[0]:.2f}; '
          f'spearman(PRES_init, rate) = {spearmanr(g.PRES_init_kPa, g.mean_rate_m3d)[0]:.2f}')

# 2. responses vs PRES_init, raw and with P_mean partialled out (ranks)
def partial(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz); ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return np.corrcoef(ex, ey)[0, 1]
rows = []
for lay in ['S01', 'S02', 'S03', 'S04']:
    for base in ['npv_MMusd', 'energy_PJ', 'dCFS_fault0_MPa', 'dCFS_fault1_MPa', 'dCFS_max_MPa']:
        c = f'{base}_L{lay}'; d = t.dropna(subset=[c])
        rows.append(dict(layout=lay, response=base, rho_PRES=spearmanr(d.PRES_init_kPa, d[c])[0],
                         partial_rho_PRES_given_Pmean=partial(d.PRES_init_kPa, d[c], d.P_mean),
                         rho_Pmean=spearmanr(d.P_mean, d[c])[0], rho_Temp_grad=spearmanr(d.Temp_grad, d[c])[0]))
r = pd.DataFrame(rows); r.to_csv(out / 'response_correlations.csv', index=False)
print('\nSpearman correlations with the responses (partial = with P_mean held fixed, on ranks):')
print(r.round(2).to_string(index=False))
print('\nPRES_init correlation with other inputs:', {p: round(spearmanr(t.PRES_init_kPa, t[p])[0], 2) for p in ['P_mean', 'Temp_grad', 'SH_azi_deg', 'E_kPa']})
