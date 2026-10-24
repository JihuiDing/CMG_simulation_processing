"""Compare the h5py extractor (post_sr3_to_npy) with the Report.exe extraction (post_CMG2npy_robust).

For each case: extract with `extract_case_sr3` into <output_dir>/h5py_npy, load the Report.exe
npy from <report_npy_dir> (made with 02_code/scripts/qc_run_post2_extraction.py), and compare
shape, zero pattern and values. Cases whose sr3 is damaged are expected to raise.

Usage (Anaconda python, needs h5py):
    python 02_code/scripts/qc_verify_sr3_extractor.py <sr3_folder> <report_npy_dir> <output_dir> [n_cases]
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

project_root = Path(__file__).resolve().parents[2]
sys.path.append(str(project_root / '02_code' / 'src'))
from post_sr3_to_npy import extract_case_sr3

property_list = ['STRESMXP', 'STRESMNP', 'STRESINT', 'PRES', 'TEMP']


def main(sr3_folder, report_dir, out_dir, n_cases=20):
    out_dir = Path(out_dir)
    npy_dir = out_dir / 'h5py_npy'
    rows = []
    for c in range(1, n_cases + 1):
        case = f'case{c}'
        t0 = time.time()
        try:
            extract_case_sr3(sr3_folder, case, property_list, npy_dir, expected_shape=(139, 248, 23),
                             expected_active=401735, dtype=np.float32, copy_local_first=True)
            status = 'extracted'
        except Exception as e:
            status = f'raised {type(e).__name__}: {str(e)[:120]}'
        dt = time.time() - t0
        for p in property_list:
            row = dict(case=case, property=p, h5py=status, seconds=round(dt, 1))
            ref_path = Path(report_dir) / f'{case}_{p}.npy'
            row['report_exe'] = 'npy' if ref_path.exists() else 'none'
            if status == 'extracted' and ref_path.exists():
                a, r = np.load(npy_dir / f'{case}_{p}.npy'), np.load(ref_path)
                nz = r != 0
                row.update(same_shape=a.shape == r.shape, same_zero_pattern=bool(np.array_equal(a != 0, nz)),
                           max_abs_diff=float(np.abs(a.astype(np.float64) - r)[nz].max()),
                           max_rel_diff=float((np.abs(a.astype(np.float64) - r) / np.abs(r))[nz].max()),
                           report_exe_all_zero_steps=[t for t in range(r.shape[-1]) if not r[..., t].any()])
            rows.append(row)
        print(f'{case}: {status} ({dt:.1f} s)', flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / 'compare_h5py_vs_report_exe.csv', index=False)
    both = df.dropna(subset=['max_rel_diff'])
    print(f'\ncompared {both["case"].nunique()} cases x {len(property_list)} properties; '
          f'same shape: {both["same_shape"].all()}, same zero pattern: {both["same_zero_pattern"].all()}')
    print(both.groupby('property')[['max_abs_diff', 'max_rel_diff']].max().to_string())
    print('\nnot compared:')
    print(df[df['max_rel_diff'].isna()].drop_duplicates('case')[['case', 'h5py', 'report_exe']].to_string(index=False))
    print('\nReport.exe arrays with all-zero time steps:')
    print(both[both['report_exe_all_zero_steps'].map(len) > 0][['case', 'property', 'report_exe_all_zero_steps']].to_string(index=False))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 20)
