"""Low tail of the active-cell porosity of realizations 542-741 (read-only).

For each realization: number of active cells with porosity below 1e-7 ... 1e-2, the minimum
non-zero porosity, and whether its params3 runs failed. Writes poro_low_tail.csv.

Usage (Anaconda python): python poro_low_tail.py
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

project_root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(project_root / '02_code' / 'src'))
from pre_CMG_format_decompress import CMG_format_decompress  # noqa: E402

sim_root = project_root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files'
null_path = sim_root / 'data_gridfiles' / '260403_JD_geothermal_flow_null_all.dat'
thresholds = [1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2]
failed = {557: 'failed again after floor 1e-7', 627: 'failed again after floor 1e-7', 734: 'finished after floor 1e-7'}


def low_tail(r):
    path = sim_root / 'data_properties' / f'JD_GEOTHERMAL_{r}_PORO.dat'
    for attempt in range(3):                         # transient Z: read errors
        phi = CMG_format_decompress(path)
        if phi.size == ACTIVE.size:
            break
        print(f'{path.name}: {phi.size} values (attempt {attempt + 1}), rereading', flush=True)
    else:
        raise RuntimeError(f'{path.name}: {phi.size} values, expected {ACTIVE.size}')
    a = phi[ACTIVE]
    row = {'real': r, 'n_zero': int((a == 0).sum()), 'min_nonzero': a[a > 0].min()}
    row.update({f'n_lt_{t:.0e}': int((a < t).sum()) for t in thresholds})
    return row


ACTIVE = CMG_format_decompress(null_path) > 0

if __name__ == '__main__':
    with Pool(8) as pool:
        rows = pool.map(low_tail, range(542, 742))
    df = pd.DataFrame(rows)
    df['params3'] = df['real'].map(failed).fillna('')
    df.to_csv(Path(__file__).with_name('poro_low_tail.csv'), index=False)
    cols = ['n_zero'] + [f'n_lt_{t:.0e}' for t in thresholds]
    print(df.sort_values('n_lt_1e-04', ascending=False).head(15).to_string(index=False))
    for c in cols:
        rank = df[c].rank(ascending=False, method='min')
        print(f'{c}: rank of 557/627/734 = {[int(rank[df.real == r].iloc[0]) for r in (557, 627, 734)]}, '
              f'median {df[c].median():g}, max {df[c].max()}')
