"""Check 0_DGSA_select_params3_sim_results.csv (post4_assemble_sim_results.ipynb, 2026-11-02). Read-only on the data.
1. Independent rebuild from the source files without post_assemble_sim_results: realization from the case list's
   PORO file, layout key from its well columns, NPV and I_dFST from the post2 / post3 summaries; must be identical.
2. The sources: 800 cases usable in the post1 check, no note in the NPV and area-integral summaries, area-integral
   settings (layers 2-22, noise floor 1e-4, to 2060-01-01, start 2030-01-01), facility cost 90 MM$.
3. The 12 porosity-floor reruns (realizations 557, 627, 734): the values are those of the reruns
   (../2026-10-28_params3_failed_cases/floor_rerun_outputs_check.csv).
4. Recomputation for a sample (extremes + random): NPV from the stored energy/water profiles with the post2 settings,
   I_dFST from the sr3 over Z: with post_delta_fst.area_integral_case_row.
Usage (Anaconda python): python check_sim_results.py [n_random]"""
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from post_calculate_npv import EconParams, evaluate_folder, load_case_table, load_grid  # noqa: E402
from post_delta_cfs import load_fault_cells                                         # noqa: E402
from post_delta_fst import area_integral_case_row                                   # noqa: E402

G = root / '01_data' / 'geothermal_Vienna'
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
P = '0_DGSA_select_params3_'
problems = []


def check(ok, msg):
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok:
        problems.append(msg)


t = pd.read_csv(F / f'{P}sim_results.csv')
cl = pd.read_csv(F / f'{P}case_list.csv').sort_values('case').reset_index(drop=True)
npv = pd.read_csv(F / f'{P}npv_summary.csv').set_index('case')
ai = pd.read_csv(F / f'{P}dFST_area_integral_summary.csv').set_index('case')
chk = pd.read_csv(F / f'{P}sim_check_summary.csv')

print('[1 rebuild from the sources]')
check(list(t.columns) == ['realization', 'layout_key', 'npv_MMusd', 'dFST_area_sum_km2'] and len(t) == len(cl) == 800,
      f'columns {list(t.columns)}, {len(t)} rows = case list')
real = cl['PORO_file'].str.replace('_PORO.dat', '', regex=False)
check((t['realization'] == real).all(), 'realization = PORO file of the case, in case order')
def key(r):
    inj = sorted((int(r[f'INJ{n}_I']), int(r[f'INJ{n}_J'])) for n in (1, 2, 3))
    pro = sorted((int(r[f'PRO{n}_I']), int(r[f'PRO{n}_J'])) for n in (1, 2, 3))
    return 'I' + '_'.join(f'{i}-{j}' for i, j in inj) + '|P' + '_'.join(f'{i}-{j}' for i, j in pro)
check((t['layout_key'] == cl.apply(key, axis=1)).all(), 'layout_key = well cells of the case list, each group sorted by (i, j)')
pairs = pd.DataFrame({'id': cl.layout_id, 'key': t.layout_key}).drop_duplicates()
check(len(pairs) == pairs.id.nunique() == pairs.key.nunique() == 4, f'4 layouts, one key each: {dict(pairs.values)}')
e = (npv.loc[cl.case, 'npv_usd'] / 1e6).to_numpy()
d = np.abs(t['npv_MMusd'].to_numpy() - e)
check((d / np.abs(e)).max() < 1e-12, f'npv_MMusd = npv_usd / 1e6 of the NPV summary (max diff {(d / np.spacing(np.abs(e))).max():.0f} units of the last digit, '
      f'{d.max():.1e} MM$: csv round trip)')
check(np.array_equal(t['dFST_area_sum_km2'].to_numpy(), ai.loc[cl.case, 'dFST_area_integral_km2'].to_numpy()), 'dFST_area_sum_km2 = area-integral summary (exact)')
check(t[['npv_MMusd', 'dFST_area_sum_km2']].notna().all().all(), 'no empty result')

print('\n[2 sources]')
check(len(chk) == 800 and (chk.use_case == 'y').all(), f"post1 check: {(chk.use_case == 'y').sum()} of {len(chk)} cases usable")
check((npv['npv_note'].fillna('') == '').all() and (ai['dfst_ai_note'].fillna('') == '').all(), 'no note in the NPV and area-integral summaries')
check((ai.k_range == '2-22').all() and (ai.noise_floor == 1e-4).all() and (ai.end_date_used == '2060-01-01').all() and (ai.start_date == '2030-01-01').all(),
      'area integral: layers 2-22, noise floor 1e-4, 2030-01-01 -> 2060-01-01')
check(np.allclose(npv['capex_facility_fixed_usd'], 90e6), 'NPV facility cost 90 MM$')
s = ai[[c for c in ai.columns if c.endswith('_dFST_area_integral_km2')]].sum(axis=1)
check(np.allclose(s, ai['dFST_area_integral_km2'], atol=2e-9), 'I_dFST = sum of the faults')

print('\n[3 porosity-floor reruns]')
fr = pd.read_csv(root / '03_results' / '2026-10-28_params3_failed_cases' / 'floor_rerun_outputs_check.csv').set_index('case')
tt = t.assign(case=cl.case).set_index('case')
d_npv = np.max(np.abs(tt.loc[fr.index, 'npv_MMusd'] - fr['npv_MMusd_new']))
d_i = np.max(np.abs(tt.loc[fr.index, 'dFST_area_sum_km2'] - fr['I_km2_new']))
check(d_npv < 1e-9 and d_i < 1e-9, f'{len(fr)} reruns ({sorted(fr.realization.unique())}): values of the reruns (max diff NPV {d_npv:.1e} MM$, I {d_i:.1e} km2)')

print('\n[4 recomputation of a sample]')
n = int(sys.argv[1]) if len(sys.argv) > 1 else 8
rng = np.random.default_rng(1102)
ext = {int(cl.case[tt.npv_MMusd.values.argmax()]), int(cl.case[tt.npv_MMusd.values.argmin()]),
       int(cl.case[tt.dFST_area_sum_km2.values.argmax()]), int(cl.case[tt.dFST_area_sum_km2.values.argmin()])}
sample = sorted(ext | set(rng.choice(cl.case.to_numpy(), n, replace=False).tolist()))
tmp = Path(tempfile.mkdtemp())
for c in sample:
    shutil.copy(F / f'{P}energy_water_csv' / f'case{c}_energy_water.csv', tmp)
grid = load_grid(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy')
kw = dict(params=EconParams(inter_facility_flowline=False, surface_facility_usd=90e6), facility_ij=(73, 96),
          energy_basis='net', water_basis='produced', npv_end_date='2060-01-01', k_top=5, k_bot=20,
          keep_all_cases=False, verbose=False)
cases = load_case_table(F / f'{P}case_list.csv')
re_npv = evaluate_folder(grid, tmp, case_table=cases[cases.case.isin(sample)], **kw).set_index('case').npv_usd / 1e6
d = np.max(np.abs(re_npv[sample] - tt.loc[sample, 'npv_MMusd']) / np.abs(tt.loc[sample, 'npv_MMusd']))
check(d < 1e-12, f'NPV of cases {sample} recomputed from the profiles: max rel diff {d:.1e}')
cells = load_fault_cells(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy', k_range=(2, 22))
worst, unread = 0.0, []
for c in sample:
    try:   # reads over Z: fail transiently (FACTS); copy to the local disk first, a read error is not a value error
        r = area_integral_case_row(F / f'case{c}.sr3', cells, start_date=None, end_date='2060-01-01', k_range=(2, 22),
                                   noise_floor=1e-4, n_retries=3, copy_local_first=True)
    except RuntimeError as e:
        unread.append(c)
        print(f'     case {c}: not read ({e})')
        continue
    worst = max(worst, abs(r['dFST_area_integral_km2'] - tt.at[c, 'dFST_area_sum_km2']))
    print(f'     case {c}: NPV {tt.at[c, "npv_MMusd"]:.3f} MM$ (recomputed {re_npv[c]:.3f}); I {tt.at[c, "dFST_area_sum_km2"]:.6f} km2 (from sr3 {r["dFST_area_integral_km2"]:.6f})')
check(worst < 2e-9, f'I_dFST of {len(sample) - len(unread)} sample cases recomputed from the sr3: max abs diff {worst:.1e} km2 (csv 9 decimals)')
if unread:
    print(f'note: sr3 not readable over Z: this time (transient): {unread}')
shutil.rmtree(tmp, ignore_errors=True)

print('\nRESULT: ' + ('no problems' if not problems else f'{len(problems)} problem(s):\n  ' + '\n  '.join(problems)))
