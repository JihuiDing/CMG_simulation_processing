"""Assemble the parameter table of the GA batch (2026-11-02, human request): one row per realization 742-841,
first column the realization name (prefix of its folder and property files, e.g. JD_GEOTHERMAL_742), then the 20
parameters in the order of the human's table. Temp_grad and P_mean from the Petrel file 261028 (full precision),
the Petrel parameters fixed in the ensemble at the table's values, the CMG parameters from the GA sample file (the
values written into the dat files). Replaces the human's Excel-made version, whose THEXPCOEF had 3 digits and whose
column was named Pmax instead of PMax.
Writes processed/pre_parameter_sampling/parameters_real261028_seed5253.csv."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
D = root / '01_data' / 'geothermal_Vienna'
petrel_path = D / 'raw' / 'from_Petrel' / '261028_realization_sampled_parameters.csv'
ga_path = D / 'processed' / 'pre_parameter_sampling' / 'GA_params_all_sampled_params_seed5253.csv'
out_path = D / 'processed' / 'pre_parameter_sampling' / 'parameters_real261028_seed5253.csv'
PETREL_FIXED = {'P_std': 0.015, 'AC': 0.35, 'PV': 55, 'PMax': 3000, 'AZ': 180}   # fixed in the Petrel ensemble (human's table)
CMG = ['KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C', 'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C', 'E_kPa', 'PR',
       'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
ORDER = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'PV', 'PMax', 'AZ'] + CMG

rows = [l.split(',') for l in petrel_path.read_text(encoding='utf-8').splitlines() if l.startswith('JD_geothermal_')]
petrel = pd.DataFrame(rows, columns=['name', 'Temp_grad', 'P_mean', 'LOOP', 'RESULT'])
petrel['real'] = petrel['name'].str.split('_').str[-1].astype(int)
ga = pd.read_csv(ga_path)
ga['real'] = ga['PORO_file'].str.extract(r'_(\d+)_PORO')[0].astype(int)
assert ga['real'].tolist() == list(range(742, 842)) and petrel['real'].tolist() == list(range(742, 842))
for k in ('PERMX', 'TEMP'):
    assert ga[f'{k}_file'].tolist() == [f'JD_GEOTHERMAL_{r}_{k}.dat' for r in ga['real']]

t = ga[['real'] + CMG].merge(petrel[['real', 'Temp_grad', 'P_mean']], on='real', validate='one_to_one')
t['Temp_grad'] = t['Temp_grad'].astype(float)
t['P_mean'] = t['P_mean'].astype(float)
for k, v in PETREL_FIXED.items():
    t[k] = v
t.insert(0, 'realization', [f'JD_GEOTHERMAL_{r}' for r in t['real']])
t = t[['realization'] + ORDER]
t.to_csv(out_path, index=False)

# checks
back = pd.read_csv(out_path)
assert back.shape == (100, 21) and back.isna().sum().sum() == 0
assert np.array_equal(back['THEXPCOEF_1/C'].to_numpy(), ga['THEXPCOEF_1/C'].to_numpy())
strata = np.floor((back['THEXPCOEF_1/C'] - 6e-6) / 5e-6 * 100).astype(int).nunique()
print(f'{out_path.name}: {back.shape[0]} rows x {back.shape[1]} columns; realizations {back.realization.iloc[0]} - {back.realization.iloc[-1]}')
print(f'THEXPCOEF: {back["THEXPCOEF_1/C"].nunique()} distinct values, {strata} of 100 strata, equal to the dat-file values')
print('columns:', list(back.columns))
