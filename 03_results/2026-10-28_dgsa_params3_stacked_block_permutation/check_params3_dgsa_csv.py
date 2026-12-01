"""Independent check of DGSA_select_params3_dat_files/0_DGSA_select_params3_DGSA_params_responses.csv (post4 output)
against its sources, without the post4 code: parameters from the case list (CMG) and the Petrel csv, responses from the
NPV and area-integral summaries by case, missing values only for the runs not usable in the check summary; and the
stacked DGSA files against the table. Read-only. Usage: python check_params3_dgsa_csv.py"""
import io
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
G = root / '01_data' / 'geothermal_Vienna'
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
P = '0_DGSA_select_params3_'
PET = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'PV', 'PMax', 'AZ']
CMG = ['KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C', 'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C',
       'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
problems = []


def check(ok, msg):
    print(('  ok  ' if ok else '  FAIL') + ' ' + msg)
    if not ok:
        problems.append(msg)


t = pd.read_csv(F / f'{P}DGSA_params_responses.csv')
cl = pd.read_csv(F / f'{P}case_list.csv')
npv = pd.read_csv(F / f'{P}npv_summary.csv')
ai = pd.read_csv(F / f'{P}dFST_area_integral_summary.csv')
chk = pd.read_csv(F / f'{P}sim_check_summary.csv'); chk['case'] = chk.case.str[4:].astype(int)
lines = (G / 'raw/from_Petrel/261027_realization_sampled_parameters.csv').read_text().splitlines()
h = next(i for i, l in enumerate(lines) if l.startswith('Parameter,'))
pet = pd.read_csv(io.StringIO('\n'.join([lines[h]] + [l for l in lines[h + 1:] if l.startswith('JD_')])), keep_default_na=False)
pet['PORO_file'] = 'JD_GEOTHERMAL_' + pet.Parameter.str.extract(r'_(\d+)$')[0] + '_PORO.dat'

print(f'table: {t.shape[0]} rows x {t.shape[1]} columns')
print('columns:', list(t.columns))
layouts = sorted(cl.layout_id.unique())
resp = [c for c in t.columns if '_L' in c and not c.startswith('note')]
print('response columns:', resp)

print('\n[structure]')
check(t.param_id.tolist() == list(range(1, 201)), 'param_id 1..200 in order')
check(not any(c in t.columns for c in ('Zmin', 'Zmax')), 'no Zmin/Zmax')
params = [c for c in t.columns if c != 'param_id' and c not in resp and not c.startswith('note')]
check(sorted(params) == sorted(PET + CMG), f'parameters are the 7 Petrel + 13 CMG ({len(params)} columns: {params})')
check(params == PET + CMG, 'order: Petrel parameters first, then CMG')
check(t[params].notna().all().all(), 'no missing parameter value')

print('\n[parameters vs sources]')
sets = cl.drop_duplicates('param_id').sort_values('param_id').reset_index(drop=True)
check(np.allclose(t[CMG].to_numpy(float), sets[CMG].to_numpy(float), rtol=1e-12, atol=0), 'CMG parameters = case list (per param_id)')
m = sets[['param_id', 'PORO_file']].merge(pet[['PORO_file'] + PET], on='PORO_file', how='left')
check(m[PET].notna().all().all(), 'every set has its realization in the Petrel csv')
d = np.abs(t[PET].to_numpy(float) - m[PET].to_numpy(float)) / np.abs(m[PET].to_numpy(float))
check(d.max() < 1e-12, f'Petrel parameters = Petrel csv of the set\'s realization (max rel diff {d.max():.1e})')
check(sets.PORO_file.str.extract(r'_(\d+)_')[0].astype(int).tolist() == list(range(542, 742)), 'param_id n = realization 541 + n')

print('\n[responses vs summaries]')
src = {'npv_MMusd': (npv, 'npv_usd', 1e-6), 'dFST_area_sum_km2': (ai, 'dFST_area_integral_km2', 1.0)}
for f in (0, 1):
    src[f'dFST_area_fault{f}_km2'] = (ai, f'fault{f}_dFST_area_integral_km2', 1.0)
for L in layouts:
    cases = cl[cl.layout_id == L][['case', 'param_id']]
    for col in [c for c in resp if c.endswith(f'_L{L}')]:
        base = col.rsplit('_L', 1)[0]
        df, scol, scale = src[base]
        exp = cases.merge(df[['case', scol]], on='case', how='left').set_index('param_id')[scol] * scale
        got = t.set_index('param_id')[col]
        both = exp.notna() & got.notna()
        same_nan = (exp.isna() == got.isna()).all()
        err = (np.abs(got[both] - exp[both]) / np.maximum(np.abs(exp[both]), 1e-12)).max()
        check(same_nan and err < 1e-12, f'{col}: = {scol} of its case (max rel diff {err:.1e}); empty for {got.isna().sum()} sets')
usable = chk.set_index('case').use_case
for L in layouts:
    cases = cl[cl.layout_id == L].set_index('param_id').case
    bad_runs = sorted(cases[cases.map(usable) != 'y'].index)
    empty = sorted(t.loc[t[f'npv_MMusd_L{L}'].isna(), 'param_id'])
    check(bad_runs == empty, f'layout {L}: empty responses exactly for the unusable runs (param_id {empty})')
    nn = t.loc[t[f'npv_MMusd_L{L}'].isna(), f'note_L{L}'].notna().all() if f'note_L{L}' in t.columns else True
    check(nn, f'layout {L}: every empty row has a note')

print('\n[values]')
for c in resp:
    s = t[c].dropna()
    print(f'  {c:28s} n {len(s):3d}  min {s.min():10.4g}  median {s.median():10.4g}  max {s.max():10.4g}')
neg = [c for c in resp if c.startswith('dFST') and (t[c] < 0).any()]
check(not neg, f'area integrals >= 0 {neg}')
for L in layouts:
    if f'dFST_area_fault0_km2_L{L}' in t.columns:
        s = t[f'dFST_area_fault0_km2_L{L}'] + t[f'dFST_area_fault1_km2_L{L}']
        check(np.allclose(s.dropna(), t[f'dFST_area_sum_km2_L{L}'].dropna()), f'layout {L}: fault0 + fault1 = sum')

print('\n[stacked DGSA files vs the table]')
sp = pd.read_csv(F / f'{P}DGSA_stacked_parameters.csv'); sr = pd.read_csv(F / f'{P}DGSA_stacked_responses.csv')
c2 = cl.sort_values('case')
check(len(sp) == len(sr) == 800, 'stacked files have 800 rows (case order)')
check(list(sp.columns) == params + ['layout'], 'stacked parameters = table parameters + layout')
exp_p = c2[['param_id']].merge(t[['param_id'] + params], on='param_id', how='left')
check(np.allclose(sp[params].to_numpy(float), exp_p[params].to_numpy(float), rtol=1e-12, atol=0), 'stacked parameter values = table')
check((sp.layout.values == c2.layout_id.map({L: n + 1 for n, L in enumerate(layouts)}).values).all(), 'layout codes 1-4 = S01-S04 of the case')
for r in ('npv_MMusd', 'dFST_area_sum_km2'):
    e = np.array([t.set_index('param_id').at[p, f'{r}_L{L}'] for p, L in zip(c2.param_id, c2.layout_id)])
    ok = (np.isnan(e) == sr[r].isna().values).all() and np.allclose(sr[r].dropna(), e[~np.isnan(e)], rtol=1e-12)
    check(ok, f'stacked {r} = table')

print('\nPROBLEMS: ' + '; '.join(problems) if problems else '\nNo problems found.')
