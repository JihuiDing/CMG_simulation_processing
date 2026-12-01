"""Initial (2030) max fault stress ratio expected at the GA stress corner (SH -8.68, Sh -5.25, Sv -13.09 MPa/km, SH_azi 178),
from the 800 params3 runs: regression of fault<f>_max_FST_start on the stress parameters (quadratic in SH_azi, plus
PRES_init), and the params3 sets nearest to the corner. The table note gives 0.43 / 0.466, the params3 maxima."""
import numpy as np, pandas as pd
F = '../../01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params3_dat_files/0_DGSA_select_params3_dFST_summary.csv'
d = pd.read_csv(F, keep_default_na=False, na_values=['']).drop_duplicates('param_id')   # the start state does not depend on the layout
X = lambda t: np.column_stack([np.ones(len(t)), t['SH_MPa/km'], t['Sh_MPa/km'], t['Sv_MPa/km'], t['SH_azi_deg'], t['SH_azi_deg'] ** 2, t['PRES_init_kPa']])
corner = pd.DataFrame({'SH_MPa/km': [-8.68], 'Sh_MPa/km': [-5.25], 'Sv_MPa/km': [-13.09], 'SH_azi_deg': [178], 'PRES_init_kPa': [24500]})
for f in (0, 1):
    y = d[f'fault{f}_max_FST_start'].to_numpy()
    b, *_ = np.linalg.lstsq(X(d), y, rcond=None)
    res = y - X(d) @ b
    print(f'fault{f}: params3 max_FST_start {y.min():.3f}-{y.max():.3f}; fit R2 {1 - res.var() / y.var():.3f}, residual std {res.std():.4f}; '
          f'predicted at the corner {(X(corner) @ b)[0]:.3f}')
z = ((d['Sh_MPa/km'] + 5.25) / 0.552) ** 2 + ((d['Sv_MPa/km'] + 13.09) / 1.247) ** 2 + ((d['SH_azi_deg'] - 178) / 20) ** 2
print('params3 sets nearest the corner (Sh, Sv, SH_azi scaled by their ranges):')
print(d.assign(dist=z).nsmallest(4, 'dist')[['param_id', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg', 'SH_MPa/km', 'fault0_max_FST_start', 'fault1_max_FST_start']].round(3).to_string(index=False))
# where the params3 fault1 maximum sits, and the fault1 prediction over SH_azi at the corner's gradients
i = d['fault1_max_FST_start'].idxmax()
print('params3 fault1 maximum:', d.loc[i, ['param_id', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg', 'SH_MPa/km', 'fault1_max_FST_start']].round(3).to_dict())
y = d['fault1_max_FST_start'].to_numpy(); b, *_ = np.linalg.lstsq(X(d), y, rcond=None)
az = np.arange(158, 179, 2.0)
c = pd.concat([corner] * len(az), ignore_index=True).assign(SH_azi_deg=az)
print('fault1 predicted at the corner gradients by SH_azi:', ', '.join(f'{a:.0f}: {p:.3f}' for a, p in zip(az, X(c) @ b)))
y0 = d['fault0_max_FST_start'].to_numpy(); b0, *_ = np.linalg.lstsq(X(d), y0, rcond=None)
print('fault0 predicted at the corner gradients by SH_azi:', ', '.join(f'{a:.0f}: {p:.3f}' for a, p in zip(az, X(c) @ b0)))
