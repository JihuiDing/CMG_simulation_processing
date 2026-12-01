"""Check of the ordered_real_list area-integral rerun with max_FST (Sherlock job 50922811, 2026-11-03), the dFST summary
(job 50921818) and the assembled 0_ordered_real_list_sim_results.csv (post4_assemble_sim_results.ipynb). Read-only.
1. Area-integral csv: 400 values, no note, settings, case-list columns = case list, I = sum of the faults; the I values
   unchanged by the rerun (the 12 cases of check_ordered_real_list_results.log at 6 decimals; cases 1-2 of the
   earlier csv at full precision, copy in the session scratchpad if given as argument).
2. max_FST of the area-integral csv = the dFST csv (every case, per fault, with date, cell and start maximum; same
   layers and dates); max_FST >= max_FST_loaded and >= the start maximum; max over the faults.
3. sim_results: rebuilt independently from the case list and the summaries; identical.
Usage (Anaconda python): python check_ordered_real_list_assembly.py [old area-integral csv (head)]"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
root = here.parents[1]
F = root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files' / 'ordered_real_list_dat_files'
P = '0_ordered_real_list_'
problems = []


def check(ok, msg):
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok:
        problems.append(msg)


cl = pd.read_csv(F / f'{P}case_list.csv').sort_values('case').reset_index(drop=True)
ai = pd.read_csv(F / f'{P}dFST_area_integral_summary.csv').sort_values('case').reset_index(drop=True)
fst = pd.read_csv(F / f'{P}dFST_summary.csv').sort_values('case').reset_index(drop=True)
npv = pd.read_csv(F / f'{P}npv_summary.csv').set_index('case')
t = pd.read_csv(F / f'{P}sim_results.csv')
faults = (0, 1)

print('[1 area-integral csv]')
cols = list(cl.columns)
check(len(ai) == len(cl) and list(ai.columns[:len(cols)]) == cols and (ai.case == cl.case).all(), f'{len(ai)} rows, case-list columns in front')
check(ai.dFST_area_integral_km2.notna().all() and ai.max_FST.notna().all() and (ai.dfst_ai_note.fillna('') == '').all(), 'every case has I and max_FST, no note')
check((ai.k_range == '2-22').all() and (ai.noise_floor == 1e-4).all() and (ai.start_date == '2030-01-01').all() and (ai.end_date_used == '2060-01-01').all(),
      'layers 2-22, noise floor 1e-4, 2030-01-01 -> 2060-01-01')
check(np.allclose(ai[[f'fault{f}_dFST_area_integral_km2' for f in faults]].sum(axis=1), ai.dFST_area_integral_km2, atol=2e-9), 'I = sum of the faults')
old = {int(m[1]): float(m[2]) for m in re.finditer(r'case (\d+): NPV .*?; I ([\d.]+) km2', (here / 'check_ordered_real_list_results.log').read_text())}
a = ai.set_index('case')
d = max(abs(a.at[c, 'dFST_area_integral_km2'] - v) for c, v in old.items())
check(len(old) == 12 and d <= 5e-7, f'I of the 12 cases recorded before the rerun unchanged (max diff {d:.1e}, log has 6 decimals)')
if len(sys.argv) > 1:
    h = pd.read_csv(sys.argv[1]).set_index('case')
    k = [c for c in h.columns if c in a.columns and c not in cols and h[c].dtype != object]
    dd = max(abs(a.loc[h.index, c] - h[c]).max() for c in k)
    check(dd == 0, f'cases {h.index.tolist()}: {len(k)} numeric columns of the earlier csv identical (max diff {dd:.1e})')

print('\n[2 max_FST: area-integral csv vs dFST csv]')
check((fst.case == ai.case).all() and (fst.fst_note.fillna('') == '').all() and fst.max_FST.notna().all(), 'dFST csv: 400 cases, no note')
check((fst.k_range == '2-22').all() and (fst.start_date == '2030-01-01').all() and (fst.end_date_used == '2060-01-01').all(), 'dFST csv: same layers and dates')
for col in ['max_FST'] + [f'fault{f}_{x}' for f in faults for x in ('max_FST', 'max_FST_start')]:
    dm = np.abs(ai[col] - fst[col]).max()     # the dFST csv is written with %.6f (sherlock_post_delta_FST.py), the area integral with %.8g
    check(dm <= 5e-7 + 1e-9, f'{col}: max diff {dm:.1e} (dFST csv rounded to 6 decimals)')
for col in [f'fault{f}_{x}' for f in faults for x in ('FST_date', 'FST_ijk')]:
    check((ai[col] == fst[col]).all(), f'{col}: identical ({(ai[col] != fst[col]).sum()} differ)')
check(np.allclose(ai.max_FST, ai[[f'fault{f}_max_FST' for f in faults]].max(axis=1)), 'max_FST = max over the faults')
check(all((ai[f'fault{f}_max_FST'] >= ai[f'fault{f}_max_FST_loaded'] - 1e-12).all() and (ai[f'fault{f}_max_FST'] >= ai[f'fault{f}_max_FST_start']).all() for f in faults),
      'per fault: max_FST >= max_FST_loaded and >= max_FST_start')
st = ai[[f'fault{f}_max_FST_start' for f in faults]].max(axis=1)
gain = ai.max_FST - st
print(f"     initial max FST {st.min():.4f}-{st.max():.4f} (fault1 {ai.fault1_max_FST_start.unique().round(4)}), max_FST {ai.max_FST.min():.4f}-{ai.max_FST.max():.4f}; "
      f"maximum at the start in {(ai.fault1_FST_date == '2030-01-01').sum()} cases (fault1); largest gain {gain.max():.4f} (case {int(ai.case[gain.idxmax()])}); "
      f"cases above 0.6: {(ai.max_FST > 0.6).sum()}")
print('     max_FST per layout (min / median / max): ' + '; '.join(
    f"{l} {g.min():.4f} / {g.median():.4f} / {g.max():.4f}" for l, g in ai.groupby('layout_id').max_FST))

print('\n[3 sim_results]')
check(list(t.columns) == ['realization', 'layout_key', 'npv_MMusd', 'dFST_area_sum_km2', 'max_FST'] and len(t) == len(cl), f'columns {list(t.columns)}, {len(t)} rows')
check((t.realization == cl.PORO_file.str.replace('_PORO.dat', '', regex=False)).all(), 'realization = PORO file, in case order (742-841 per layout)')


def key(r):
    inj = sorted((int(r[f'INJ{n}_I']), int(r[f'INJ{n}_J'])) for n in (1, 2, 3))
    pro = sorted((int(r[f'PRO{n}_I']), int(r[f'PRO{n}_J'])) for n in (1, 2, 3))
    return 'I' + '_'.join(f'{i}-{j}' for i, j in inj) + '|P' + '_'.join(f'{i}-{j}' for i, j in pro)


check((t.layout_key == cl.apply(key, axis=1)).all(), 'layout_key = well cells, each group sorted by (i, j)')
e = (npv.loc[cl.case, 'npv_usd'] / 1e6).to_numpy()
check((np.abs(t.npv_MMusd.to_numpy() - e) / np.abs(e)).max() < 1e-12, 'npv_MMusd = npv_usd / 1e6 (csv round trip)')
check(np.array_equal(t.dFST_area_sum_km2.to_numpy(), ai.dFST_area_integral_km2.to_numpy()), 'dFST_area_sum_km2 = area-integral csv (exact)')
check(np.array_equal(t.max_FST.to_numpy(), ai.max_FST.to_numpy()), 'max_FST = area-integral csv (exact)')
check(t.notna().all().all(), 'no empty cell')

print('\nRESULT: ' + ('no problems' if not problems else f'{len(problems)} problem(s):\n  ' + '\n  '.join(problems)))
