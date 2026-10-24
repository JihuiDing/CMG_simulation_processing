"""Why is SH_azi sensitive in DGSA? Responses vs SH azimuth, and the initial stress resolved on the faults."""
import sys
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, rankdata

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
sys.path.insert(0, str(repo / '02_code/src'))
from post_delta_cfs import fault_normals, load_fault_cells
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files'
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
t = pd.read_csv(D / '0_DGSA_select_params_DGSA_params_responses.csv')
mu = 0.55

print(f"SH_azi range {t.SH_azi_deg.min():.1f}-{t.SH_azi_deg.max():.1f} deg")
cells = load_fault_cells(repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy')
faults = cells.groupby('fault_id')[['dip_deg', 'dip_azimuth_deg']].median()
faults['strike_deg'] = (faults['dip_azimuth_deg'] - 90) % 360
print(faults.round(1).to_string())

# 1. responses vs SH_azi (rank correlation and partial with P_mean fixed)
def partial(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz); ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return np.corrcoef(ex, ey)[0, 1]
rows = []
for lay in ['S01', 'S02', 'S03', 'S04']:
    for base in ['npv_MMusd', 'energy_PJ', 'dCFS_fault0_MPa', 'dCFS_fault1_MPa', 'dCFS_max_MPa']:
        c = f'{base}_L{lay}'; d = t.dropna(subset=[c])
        rows.append(dict(layout=lay, response=base, rho_SH_azi=spearmanr(d.SH_azi_deg, d[c])[0],
                         partial_given_Pmean=partial(d.SH_azi_deg, d[c], d.P_mean)))
r = pd.DataFrame(rows); r.to_csv(out / 'response_correlations_SH_azi.csv', index=False)
print('\nSpearman with SH_azi (partial: P_mean fixed):'); print(r.round(2).to_string(index=False))

# 2. initial effective stress resolved on each fault's median plane, per parameter set
# (gradients are effective stresses, compression positive; depth 2.8 km, mid reservoir)
z = 2.8
rows = []
for _, p in t.iterrows():
    th = np.radians(p.SH_azi_deg)
    vH = np.array([np.sin(th), np.cos(th), 0.0]); vh = np.array([np.cos(th), -np.sin(th), 0.0]); vv = np.array([0, 0, 1.0])
    S = (abs(p['SH_MPa/km']) * np.outer(vH, vH) + abs(p['Sh_MPa/km']) * np.outer(vh, vh) + abs(p['Sv_MPa/km']) * np.outer(vv, vv)) * z
    row = dict(param_id=p.param_id, SH_azi_deg=p.SH_azi_deg)
    for f, fr in faults.iterrows():
        n = fault_normals(fr.dip_deg, fr.dip_azimuth_deg)
        tr = S @ n; sn = tr @ n; tau = np.linalg.norm(tr - sn * n)
        row[f'fault{f}_tau_over_sn'] = tau / sn
        row[f'fault{f}_angle_SH_strike_deg'] = (p.SH_azi_deg - fr.strike_deg + 90) % 180 - 90
    rows.append(row)
s = pd.DataFrame(rows).merge(t, on=['param_id', 'SH_azi_deg'])
s[['param_id', 'SH_azi_deg'] + [c for c in s.columns if c.startswith('fault')]].to_csv(out / 'initial_stress_on_faults.csv', index=False)
for f in faults.index:
    c = f'fault{f}_tau_over_sn'
    print(f"\nfault{f}: angle SH-strike {s[f'fault{f}_angle_SH_strike_deg'].min():.0f} to {s[f'fault{f}_angle_SH_strike_deg'].max():.0f} deg; "
          f"initial tau/sigma_n' {s[c].min():.3f}-{s[c].max():.3f} (mu = {mu}); spearman(SH_azi, tau/sn) = {spearmanr(s.SH_azi_deg, s[c])[0]:.2f}")
    for lay in ['S01', 'S02', 'S03', 'S04']:
        y = s[f'dCFS_fault{f}_MPa_L{lay}']; m = y.notna()
        print(f"   {lay}: spearman(tau/sn, dCFS_fault{f}) = {spearmanr(s[c][m], y[m])[0]:.2f}, "
              f"partial given P_mean = {partial(s[c][m], y[m], s.P_mean[m]):.2f}")
# binned medians of dCFS fault1 (the max) vs SH_azi
s['bin'] = pd.qcut(s.SH_azi_deg, 5)
print('\nmedian dCFS by SH_azi quintile (MPa):')
print(s.groupby('bin', observed=True)[[f'dCFS_max_MPa_L{l}' for l in ['S01', 'S02', 'S03', 'S04']] + ['fault1_tau_over_sn', 'fault0_tau_over_sn']].median().round(3).to_string())
