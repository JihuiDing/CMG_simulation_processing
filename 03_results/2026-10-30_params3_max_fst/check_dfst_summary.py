"""Check the Sherlock dFST summary of DGSA_select_params3 (sherlock_post_delta_FST.py --k-range 2,22, 2026-10-30):
1. completeness and settings (800 rows with values, layers 2-22, 2030 -> 2060);
2. internal relations per fault: max_FST >= max_FST_start, max_FST >= p99_FST, FST_at_max - FST_start_at_max = max_dFST,
   totals = max over the faults;
3. against the area-integral csv: max_FST >= max_FST_loaded, and equal when the maximum cell was loaded (max_FST grew
   above the start maximum by more than the noise floor);
4. independent recomputation of a sample of cases with post_delta_fst.fst_case_row over Z: (same settings).
Read-only. Usage (Anaconda python): python check_dfst_summary.py [n_sample]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from post_delta_cfs import load_fault_cells          # noqa: E402
from post_delta_fst import fst_case_row              # noqa: E402

F = root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
P = '0_DGSA_select_params3_'
TOL = 2e-6     # the csv is written with 6 decimals
problems = []


def check(ok, msg):
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok:
        problems.append(msg)


d = pd.read_csv(F / f'{P}dFST_summary.csv', keep_default_na=False, na_values=[''])
ai = pd.read_csv(F / f'{P}dFST_area_integral_summary.csv').set_index('case')
cl = pd.read_csv(F / f'{P}case_list.csv')
check(len(d) == 800 and d['case'].tolist() == cl['case'].tolist(), f'{len(d)} rows, case order = case list')
check((d['fst_note'].fillna('') == '').all(), 'no fst_note')
num = [c for c in d.columns if c.startswith('fault') and not c.endswith(('date', 'ijk'))] + ['max_dFST', 'max_FST']
check(d[num].notna().all().all(), 'no missing value in the FST columns')
check((d['k_range'] == '2-22').all() and (d['start_date'] == '2030-01-01').all() and (d['end_date_used'] == '2060-01-01').all(),
      'settings: layers 2-22, 2030-01-01 -> 2060-01-01')
check((d[['fault0_n_tensile_cells', 'fault1_n_tensile_cells']] == 0).all().all(), 'no tensile fault cells')
cnt = ['fault0_n_cells', 'fault0_n_inactive_cells', 'fault1_n_cells', 'fault1_n_inactive_cells']
check((d[cnt].to_numpy() == ai.loc[d['case'], cnt].to_numpy()).all() and (d['fault0_n_cells'] == 5838).all() and (d['fault1_n_cells'] == 9154).all(),
      'cell counts equal the area-integral csv (5838 / 9154 active; fault1 has 2 inactive cells in layers 2-22)')

for f in ('fault0', 'fault1'):
    check((d[f'{f}_max_FST'] >= d[f'{f}_max_FST_start'] - TOL).all(), f'{f}: max_FST >= max_FST_start')
    check((d[f'{f}_max_FST'] >= d[f'{f}_p99_FST'] - TOL).all(), f'{f}: max_FST >= p99_FST')
    check(np.allclose(d[f'{f}_FST_at_max'] - d[f'{f}_FST_start_at_max'], d[f'{f}_max_dFST'], atol=TOL),
          f'{f}: FST_at_max - FST_start_at_max = max_dFST')
    check((d[f'{f}_max_FST'] >= d[f'{f}_FST_at_max'] - TOL).all(), f'{f}: max_FST >= FST_at_max')
    at_start = d[f'{f}_FST_date'] == '2030-01-01'
    check(np.allclose(d.loc[at_start, f'{f}_max_FST'], d.loc[at_start, f'{f}_max_FST_start'], atol=TOL),
          f'{f}: max_FST = max_FST_start where the maximum is at 2030 ({at_start.sum()} cases)')
    loaded = ai.loc[d['case'], f'{f}_max_FST_loaded'].to_numpy()
    check((d[f'{f}_max_FST'] >= loaded - TOL).all(), f'{f}: max_FST >= max_FST_loaded (area-integral csv)')
    grew = (d[f'{f}_max_FST'] - d[f'{f}_max_FST_start'] > 1e-4).to_numpy()
    check(np.allclose(d.loc[grew, f'{f}_max_FST'], loaded[grew], atol=TOL),
          f'{f}: max_FST = max_FST_loaded where the maximum grew above the start maximum ({grew.sum()} cases)')
    print(f'     {f}: maximum at 2030 in {at_start.sum()} cases, at 2060 in {(~at_start).sum()}; '
          f'max_FST - max_FST_start: median {(d[f"{f}_max_FST"] - d[f"{f}_max_FST_start"]).median():.4f}, '
          f'max {(d[f"{f}_max_FST"] - d[f"{f}_max_FST_start"]).max():.4f}; '
          f'max_FST - p99: median {(d[f"{f}_max_FST"] - d[f"{f}_p99_FST"]).median():.4f}, max {(d[f"{f}_max_FST"] - d[f"{f}_p99_FST"]).max():.4f}')
    vc = d[f'{f}_FST_ijk'].value_counts()
    print(f'     {f}: cell of the maximum: {len(vc)} distinct; most frequent {vc.index[0]} ({vc.iloc[0]} cases), '
          f'{", ".join(f"{k} ({v})" for k, v in vc.iloc[1:4].items())}')
check(np.allclose(d['max_FST'], d[['fault0_max_FST', 'fault1_max_FST']].max(axis=1), atol=TOL), 'max_FST = max over the faults')
check(np.allclose(d['max_dFST'], d[['fault0_max_dFST', 'fault1_max_dFST']].max(axis=1), atol=TOL), 'max_dFST = max over the faults')

# 4. independent recomputation over Z:
n = int(sys.argv[1]) if len(sys.argv) > 1 else 10
rng = np.random.default_rng(2026)
extremes = {int(d.loc[d['fault1_max_FST'].idxmax(), 'case']), int(d.loc[d['fault0_max_FST'].idxmax(), 'case']),
            int(d.loc[d['fault1_max_FST'].idxmin(), 'case']), int(d.loc[d['fault1_p99_FST'].idxmax(), 'case'])}
sample = sorted(extremes | set(rng.choice(d['case'].to_numpy(), n, replace=False).tolist()))
cells = load_fault_cells(root / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy', k_range=(2, 22))
dd = d.set_index('case')
worst = 0.0
for c in sample:
    r = fst_case_row(F / f'case{c}.sr3', cells, end_date='2060-01-01', k_range=(2, 22), n_retries=3)
    for k, v in r.items():
        if k in ('start_date', 'end_date_used', 'k_range'):
            continue
        s = dd.loc[c, k]
        if isinstance(v, str):
            if s != v:
                problems.append(f'case {c} {k}: csv {s} vs recomputed {v}')
        else:
            worst = max(worst, abs(float(s) - float(v)))
            if abs(float(s) - float(v)) > TOL:
                problems.append(f'case {c} {k}: csv {s} vs recomputed {v}')
    print(f'     case {c}: recomputed; fault1 max_FST {r["fault1_max_FST"]:.6f} (csv {dd.loc[c, "fault1_max_FST"]:.6f})')
check(worst <= TOL, f'{len(sample)} cases recomputed over Z: (cases {sample}): largest difference {worst:.1e}')

print('\nRESULT: ' + ('no problems' if not problems else f'{len(problems)} problem(s):\n  ' + '\n  '.join(problems)))
