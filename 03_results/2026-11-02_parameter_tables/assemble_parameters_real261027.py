"""Parameter table of DGSA_select_params3 (realizations 542-741, LHS seed 3369), 2026-11-02, human request: one row per
realization, first column the realization name (prefix of its folder and property files, e.g. JD_GEOTHERMAL_542), then
the 20 parameters in the order of the human's table. All values from 261027_DGSA_select_params3_sampled_parameters_master.csv
(Petrel parameters at full precision, CMG parameters as written into the dat files). Replaces the human's Excel-made
version, whose THEXPCOEF had 3 digits (154 of 200 LHS strata). Zmin and Zmax are not sampled in ensemble 261027.
Writes processed/pre_parameter_sampling/parameters_real261027_seed3369.csv."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
P = root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_parameter_sampling'
master_path = P / '261027_DGSA_select_params3_sampled_parameters_master.csv'
sample_path = P / 'DGSA_select_params3_sampled_params_seed3369.csv'
out_path = P / 'parameters_real261027_seed3369.csv'
ORDER = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'PV', 'PMax', 'AZ', 'KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C',
         'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C', 'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']

m = pd.read_csv(master_path, keep_default_na=False, na_values=[''])
s = pd.read_csv(sample_path)
real = m['Parameter'].str.split('_').str[-1].astype(int)
assert real.tolist() == list(range(542, 742)), 'master not in realization order 542-741'
assert m['PORO_file'].tolist() == [f'JD_GEOTHERMAL_{r}_PORO.dat' for r in real] == s['PORO_file'].tolist()
for c in ORDER[7:]:   # the master carries the sampled CMG values unchanged
    assert np.array_equal(m[c].to_numpy(float), s[c].to_numpy(float)), c
t = m[ORDER].astype(float)
t.insert(0, 'realization', [f'JD_GEOTHERMAL_{r}' for r in real])
t.to_csv(out_path, index=False)

back = pd.read_csv(out_path)
assert back.shape == (200, 21) and back.isna().sum().sum() == 0
assert np.array_equal(back[ORDER].to_numpy(), t[ORDER].to_numpy())
strata = np.floor((back['THEXPCOEF_1/C'] - 6e-6) / 5e-6 * 200).astype(int).nunique()
print(f'{out_path.name}: {back.shape[0]} rows x {back.shape[1]} columns; {back.realization.iloc[0]} - {back.realization.iloc[-1]}; '
      f'THEXPCOEF {back["THEXPCOEF_1/C"].nunique()} distinct, {strata} of 200 strata')
