"""NPV of DGSA_select_params (seed 11, template v7) vs DGSA_select_params2 (seed 968, template v8 + two-way recycling)."""
import io, sys
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing'); P = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files'
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)

# 1. profiles of params2: complete and with increasing dates?
d = P / 'DGSA_select_params2_dat_files/0_DGSA_select_params2_energy_water_csv'
bad = []
for f in d.glob('case*_energy_water.csv'):
    e = pd.read_csv(f)
    if len(e) != 31 or not pd.to_datetime(e.end_date).is_monotonic_increasing or e.end_date.iloc[-1] != '2060-01-01':
        bad.append(f.name)
print(f"params2 profiles: {len(list(d.glob('case*_energy_water.csv')))} files, incomplete or non-increasing: {bad}")

# 2. paired comparison
def load(prefix):
    s = pd.read_csv(P / f'{prefix}_dat_files/0_{prefix}_npv_summary.csv')
    return s[['case', 'layout_id', 'param_id', 'npv_usd', 'net_energy_PJ', 'water_m3', 'revenue_pv_usd', 'capex_total_usd',
              'opex_pv_usd', 'capex_facility_fixed_usd', 'PORO_file', 'PRES_init_kPa', 'KVKH', 'FTM0', 'FTM1']]
a, b = load('DGSA_select_params'), load('DGSA_select_params2')
print('facility cost (MM$): old', a.capex_facility_fixed_usd.dropna().unique() / 1e6, 'new', b.capex_facility_fixed_usd.dropna().unique() / 1e6)
print('same realization per (layout, param_id):', (a.sort_values('case').PORO_file.values == b.sort_values('case').PORO_file.values).all())
m = a.merge(b, on=['layout_id', 'param_id'], suffixes=('_old', '_new'))
m = m.dropna(subset=['npv_usd_old', 'npv_usd_new'])
m['dnpv'] = (m.npv_usd_new - m.npv_usd_old) / 1e6
cap_vol = 3 * 10000 * 10957      # produced volume if the field ran at the 3 x 10,000 m3/d cap for 30 years
m['capped_old'] = m.water_m3_old > 0.97 * cap_vol; m['capped_new'] = m.water_m3_new > 0.97 * cap_vol
rows = []
for lay, g in m.groupby('layout_id'):
    rows.append(dict(layout=lay, n=len(g), npv_mean_old=g.npv_usd_old.mean() / 1e6, npv_mean_new=g.npv_usd_new.mean() / 1e6,
                     npv_median_old=g.npv_usd_old.median() / 1e6, npv_median_new=g.npv_usd_new.median() / 1e6,
                     pos_old=(g.npv_usd_old > 0).mean() * 100, pos_new=(g.npv_usd_new > 0).mean() * 100,
                     energy_old=g.net_energy_PJ_old.mean(), energy_new=g.net_energy_PJ_new.mean(),
                     water_Mm3_old=g.water_m3_old.mean() / 1e6, water_Mm3_new=g.water_m3_new.mean() / 1e6,
                     capped_old=g.capped_old.mean() * 100, capped_new=g.capped_new.mean() * 100,
                     capex_old=g.capex_total_usd_old.mean() / 1e6, capex_new=g.capex_total_usd_new.mean() / 1e6,
                     dnpv_median=g.dnpv.median(), share_higher=(g.dnpv > 0).mean() * 100))
t = pd.DataFrame(rows); t.to_csv(out / 'npv_by_layout_old_vs_new.csv', index=False)
pd.set_option('display.width', 250)
print('\npaired by (layout, parameter set); old = DGSA_select_params, new = DGSA_select_params2:')
print(t.round(1).to_string(index=False))

# 3. where does the change come from? classes by the old run
m['class_old'] = np.where(m.capped_old, 'rate-capped before', 'pressure-limited before')
print('\nNPV change by class (median, MM$) and energy change (median, PJ):')
print(m.groupby(['layout_id', 'class_old']).agg(n=('dnpv', 'size'), dnpv=('dnpv', 'median'),
      denergy=('net_energy_PJ_new', 'median')).round(1).to_string())
m['denergy'] = m.net_energy_PJ_new - m.net_energy_PJ_old
print('\nNPV change vs energy change: Spearman', round(spearmanr(m.dnpv, m.denergy)[0], 3))
print('dNPV per PJ (median):', round((m.dnpv / m.denergy.replace(0, np.nan)).median(), 2), 'MM$/PJ')
# the CMG parameters changed with the seed; how much of the energy change do they explain?
for c in ['PRES_init_kPa', 'KVKH', 'FTM0', 'FTM1']:
    m[f'd_{c}'] = m[f'{c}_new'] - m[f'{c}_old']
print('Spearman of the energy change with the change of each CMG parameter:', {c: round(spearmanr(m.denergy, m[f'd_{c}'])[0], 2) for c in ['PRES_init_kPa', 'KVKH', 'FTM0', 'FTM1']})
m.to_csv(out / 'npv_paired_old_vs_new.csv', index=False)
