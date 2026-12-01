"""Check of max FST in the area-integral pass (post_delta_fst.area_integral_case_row, 2026-11-03) on DGSA_select_params3:
for a sample of cases (largest max_FST, largest gain, maximum at the start, random), recompute the area-integral row from
the sr3 (local copy) and compare
- fault<f>_max_FST, _FST_date, _FST_ijk, _max_FST_start and max_FST with the dFST summary of post3_delta_FST
  (sherlock_post_delta_FST.py, layers 2-22, 2030 -> 2060): must be equal (same stresses, cells and times);
- the area-integral columns with the existing area-integral summary: unchanged.
Usage (Anaconda python): python check_area_integral_max_fst.py [n_random]"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from post_delta_cfs import load_fault_cells          # noqa: E402
from post_delta_fst import area_integral_case_row    # noqa: E402

G = root / '01_data' / 'geothermal_Vienna'
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
P = '0_DGSA_select_params3_'
fst = pd.read_csv(F / f'{P}dFST_summary.csv').set_index('case')
ai = pd.read_csv(F / f'{P}dFST_area_integral_summary.csv').set_index('case')
n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
start_max = fst.index[np.isclose(fst.max_FST, fst[['fault0_max_FST_start', 'fault1_max_FST_start']].max(axis=1))]
sample = sorted({int(fst.max_FST.idxmax()), int(fst.max_dFST.idxmax()), int(start_max[0])}
                | set(np.random.default_rng(1103).choice(fst.index.to_numpy(), n, replace=False).tolist()))
cells = load_fault_cells(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy', k_range=(2, 22))
problems = []
for c in sample:
    try:
        r = area_integral_case_row(F / f'case{c}.sr3', cells, start_date=None, end_date='2060-01-01', k_range=(2, 22),
                                   noise_floor=1e-4, n_retries=3, copy_local_first=True)
    except RuntimeError as e:
        print(f'case {c}: not read ({e})')
        continue
    bad = []
    for f in (0, 1):
        p = f'fault{f}_'
        for col in ('max_FST', 'max_FST_start'):
            if abs(r[p + col] - fst.at[c, p + col]) > 5e-7:        # csv written with 6-8 digits
                bad.append(f'{p}{col} {r[p + col]:.7f} vs {fst.at[c, p + col]:.7f}')
        for col in ('FST_date', 'FST_ijk'):
            if r[p + col] != fst.at[c, p + col]:
                bad.append(f'{p}{col} {r[p + col]} vs {fst.at[c, p + col]}')
    if abs(r['max_FST'] - fst.at[c, 'max_FST']) > 5e-7:
        bad.append(f"max_FST {r['max_FST']:.7f} vs {fst.at[c, 'max_FST']:.7f}")
    old = [k for k in ai.columns if k in r and k not in ('k_range',)]
    diff = [k for k in old if (isinstance(r[k], str) and r[k] != ai.at[c, k]) or   # csv written with %.8g
            (not isinstance(r[k], str) and abs(float(r[k]) - float(ai.at[c, k])) > 6e-8 * max(1e-3, abs(float(ai.at[c, k]))))]
    if diff:
        bad.append(f'area-integral columns changed: {diff}')
    print(f"case {c}: max_FST {r['max_FST']:.6f} (dFST csv {fst.at[c, 'max_FST']:.6f}); fault0 {r['fault0_max_FST']:.6f} at {r['fault0_FST_ijk']} "
          f"{r['fault0_FST_date']}, fault1 {r['fault1_max_FST']:.6f} at {r['fault1_FST_ijk']} {r['fault1_FST_date']}; "
          f"{len(old)} area-integral columns compared; " + ('ok' if not bad else 'FAIL ' + '; '.join(bad)))
    problems += [f'case {c}: {b}' for b in bad]
print('\nRESULT: ' + ('no problems' if not problems else '\n  '.join(problems)))
