"""Check of the DGSA_select_params3 outputs after the porosity-floor reruns (read-only on the repo data).

The 12 runs of realizations 557, 627, 734 now use the floor 1e-3 (cases 16, 86, 193, 216, 286, 393, 416,
486, 593, 616, 686, 793). Checks:
1. runs: every case usable; exactly these 12 dat files include a floored PORO file (1e-3), all others the
   original PORO file of their case-list row; the 12 slurm logs report normal termination; sr3 md5 = list.
2. profiles: the energy/water csv of the 12 re-extracted here from the sr3 (to <scratch>/profiles_new)
   equal the files in the batch folder.
3. NPV: recomputed from these profiles with the post2 Step 0 settings = npv_summary; the other 788 cases
   equal the previous values (old stacked responses, `<scratch>/old/`).
4. dFST area integral: recomputed here for the 12 = dFST_area_integral_summary; the other 788 equal the
   previous values.
5. floor effect: NPV and I of the replaced finished runs (0_finished_runs_*) vs the floored runs.
Writes floor_rerun_outputs_check.csv (the 12 cases, old and new values).

Usage (Anaconda python): python check_floor_rerun_outputs.py <scratch folder with old/ copies>
"""
import hashlib
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from extract_energy_water_from_sr3 import extract_case_checked                     # noqa: E402
from post_calculate_npv import EconParams, evaluate_folder, load_case_table, load_grid  # noqa: E402
from post_delta_cfs import load_fault_cells                                         # noqa: E402
from post_delta_fst import area_integral_case_row                                   # noqa: E402

G = root / '01_data' / 'geothermal_Vienna'
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
P = '0_DGSA_select_params3_'
CASES = [16, 86, 193, 216, 286, 393, 416, 486, 593, 616, 686, 793]
REPLACED = {193: '0_finished_runs_poro0', 216: '0_finished_runs_poro0', 286: '0_finished_runs_poro0',
            393: '0_finished_runs_poro0', 593: '0_finished_runs_poro0', 793: '0_finished_runs_PORO_floor1e-07'}
scratch = Path(sys.argv[1])
problems = []


def check(ok, msg):
    print(('  ok  ' if ok else '  FAIL') + ' ' + msg, flush=True)
    if not ok:
        problems.append(msg)


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


cl = pd.read_csv(F / f'{P}case_list.csv').set_index('case')
chk = pd.read_csv(F / f'{P}sim_check_summary.csv')
old = pd.read_csv(scratch / 'old' / f'{P}DGSA_stacked_responses.csv')     # 08:02, case order 1..800
old.index = range(1, 801)

print('[1 runs]')
check(len(chk) == 800 and (chk.use_case == 'y').all(), f'800 cases, all usable ({(chk.use_case == "y").sum()})')
floored, wrong = [], []
for c in cl.index:
    text = (F / f'case{c}.dat').read_text()
    inc = re.findall(r"^\*include '\.\./(data_properties[^/]*)/(JD_GEOTHERMAL_\d+_PORO[^']*)'", text, re.M)
    if len(inc) != 1:
        wrong.append(c); continue
    folder, name = inc[0]
    stem = cl.at[c, 'PORO_file'][:-len('.dat')]
    if folder == 'data_properties_poro_floor':
        floored.append(c)
        if name != f'{stem}_floor1e-03.dat':
            wrong.append(c)
    elif name != cl.at[c, 'PORO_file']:
        wrong.append(c)
check(floored == CASES, f'floored PORO include exactly in the 12 cases ({floored})')
check(not wrong, f'every PORO include matches the case list and the floor 1e-3 {wrong}')
md5_list = dict(l.split()[::-1] for l in (F / f'{P}sr3_md5_list.txt').read_text().splitlines() if l.strip())
md5_list = {k.lstrip('*'): v for k, v in md5_list.items()}
for c in CASES:
    logs = list(F.glob(f'slurm-*_{c}.out'))
    ok = len(logs) == 1 and 'End of Simulation: Normal Termination' in logs[0].read_text(errors='ignore')
    check(ok and md5(F / f'case{c}.sr3') == md5_list.get(f'case{c}.sr3'), f'case{c}: normal termination, sr3 md5 = list')

print('\n[2 profiles]')
new_dir, old_dir = scratch / 'profiles_new', scratch / 'profiles_old'
new_dir.mkdir(exist_ok=True); old_dir.mkdir(exist_ok=True)
for c in CASES:
    extract_case_checked(F / f'case{c}.sr3', new_dir / f'case{c}_energy_water.csv', basis='surface')
    a = pd.read_csv(new_dir / f'case{c}_energy_water.csv'); b = pd.read_csv(F / f'{P}energy_water_csv' / f'case{c}_energy_water.csv')
    num = a.columns.drop('end_date')
    same = a.shape == b.shape and (a.end_date == b.end_date).all() and np.allclose(a[num], b[num], rtol=1e-12, atol=0)
    check(same, f'case{c}: energy/water profile = re-extraction from the new sr3')
for c, d in REPLACED.items():
    extract_case_checked(F / d / f'case{c}.sr3', old_dir / f'case{c}_energy_water.csv', basis='surface')

print('\n[3 NPV]')
grid = load_grid(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy')
cases = load_case_table(F / f'{P}case_list.csv')
kw = dict(params=EconParams(inter_facility_flowline=False, surface_facility_usd=90e6), facility_ij=(73, 96),
          energy_basis='net', water_basis='produced', npv_end_date='2060-01-01', k_top=5, k_bot=20,
          keep_all_cases=False, verbose=False)
npv_new = evaluate_folder(grid, new_dir, case_table=cases[cases.case.isin(CASES)], **kw).set_index('case').npv_usd
npv_old = evaluate_folder(grid, old_dir, case_table=cases[cases.case.isin(list(REPLACED))], **kw).set_index('case').npv_usd
npv = pd.read_csv(F / f'{P}npv_summary.csv').set_index('case').npv_usd
check(npv.notna().all() and len(npv) == 800, f'npv_summary: 800 cases with an NPV ({npv.notna().sum()})')
d = (np.abs(npv_new - npv[CASES]) / np.abs(npv[CASES])).max()
check(d < 1e-12, f'NPV of the 12 = recomputation from the new profiles (max rel diff {d:.1e})')
rest = [c for c in npv.index if c not in CASES]
d = (np.abs(npv[rest] * 1e-6 - old.loc[rest, 'npv_MMusd']) / np.abs(old.loc[rest, 'npv_MMusd'])).max()
check(d < 1e-12, f'NPV of the other 788 = previous values (max rel diff {d:.1e})')

print('\n[4 dFST area integral]')
cells = load_fault_cells(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy', k_range=(2, 22))
kw_i = dict(start_date=None, end_date='2060-01-01', k_range=(2, 22), noise_floor=1e-4, n_retries=2)
I_new = {c: area_integral_case_row(F / f'case{c}.sr3', cells, **kw_i)['dFST_area_integral_km2'] for c in CASES}
I_old = {c: area_integral_case_row(F / d / f'case{c}.sr3', cells, **kw_i)['dFST_area_integral_km2'] for c, d in REPLACED.items()}
ai = pd.read_csv(F / f'{P}dFST_area_integral_summary.csv').set_index('case').dFST_area_integral_km2
check(ai.notna().all() and len(ai) == 800, f'area-integral summary: 800 cases with a value ({ai.notna().sum()})')
d = max(abs(I_new[c] - ai[c]) / ai[c] for c in CASES)
check(d < 1e-7, f'I of the 12 = recomputation from the new sr3 (max rel diff {d:.1e}; csv has 8 digits)')
d = (np.abs(ai[rest] - old.loc[rest, 'dFST_area_sum_km2']) / old.loc[rest, 'dFST_area_sum_km2']).max()
check(d < 1e-12, f'I of the other 788 = previous values (max rel diff {d:.1e})')

print('\n[5 floor effect: replaced finished run vs floor 1e-3]')
rows = []
for c in CASES:
    r = {'case': c, 'layout': cl.at[c, 'layout_id'], 'param_id': cl.at[c, 'param_id'],
         'realization': int(cl.at[c, 'PORO_file'].split('_')[2]), 'npv_MMusd_new': npv[c] * 1e-6, 'I_km2_new': ai[c]}
    if c in REPLACED:
        r.update(replaced_run=REPLACED[c].replace('0_finished_runs_', ''), npv_MMusd_old=npv_old[c] * 1e-6, I_km2_old=I_old[c])
        r['npv_rel_change'] = r['npv_MMusd_new'] / r['npv_MMusd_old'] - 1
        r['I_rel_change'] = r['I_km2_new'] / r['I_km2_old'] - 1
        if c != 793:   # the previous DGSA used the unfloored runs: its values must equal the re-evaluated old runs
            check(abs(npv_old[c] * 1e-6 / old.at[c, 'npv_MMusd'] - 1) < 1e-12 and abs(I_old[c] / old.at[c, 'dFST_area_sum_km2'] - 1) < 1e-7,
                  f'case{c}: replaced run re-evaluated = previous DGSA values')
    rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(Path(__file__).with_name('floor_rerun_outputs_check.csv'), index=False)
print(out.to_string(index=False, float_format=lambda v: f'{v:.4g}'))

print('\nPROBLEMS: ' + '; '.join(problems) if problems else '\nNo problems found.')
