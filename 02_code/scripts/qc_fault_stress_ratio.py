"""Read-only: maximum fault stress ratio tau / sigma_n' (no cohesion) per case and fault, from the sr3.

Uses the stress tensors rebuilt by post_delta_cfs (per-cell fault planes, effective stresses).
For every case of the case list: per fault, the maximum ratio over the fault cells at the first
and the last grid output, its layer, and the 99th percentile; written to a csv.

Usage (Anaconda python, from the repo root):
    python 02_code/scripts/qc_fault_stress_ratio.py <out_csv> [k_top k_bot]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

project_root = Path(__file__).resolve().parents[2]
sys.path.append(str(project_root / '02_code' / 'src'))
import post_delta_cfs as dc  # noqa: E402

data_root = project_root / '01_data' / 'geothermal_Vienna'
################## Inputs ##############################
sim_folder = data_root / 'processed' / 'pre_sim_dat_files' / 'param_clustering_dat_files'
case_list_path = sim_folder / '0_param_clustering_case_list.csv'
coor_path = data_root / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy'
################## End of Inputs #######################


def main(out_csv, k_range=None):
    cases = pd.read_csv(case_list_path)
    cells = dc.load_fault_cells(coor_path, k_range=k_range)
    rows = []
    for _, c in cases.iterrows():
        S, active, dates = dc.read_fault_stress(sim_folder / f"case{c['case']}.sr3", cells)
        used = cells[active].reset_index(drop=True)
        sigma, tau_vec = dc.resolve_on_plane(S, used[['nx', 'ny', 'nz']].to_numpy())
        ratio = np.linalg.norm(tau_vec, axis=-1) / sigma
        row = {'case': c['case'], 'layout_id': c['layout_id'], 'param_id': c['param_id'],
               'first_date': dates[0], 'last_date': dates[-1]}
        for f in sorted(used['fault_id'].unique()):
            m = (used['fault_id'] == f).to_numpy()
            for t, tag in ((0, 't0'), (-1, 'end')):
                r = ratio[m, t]
                j = int(np.argmax(r))
                row[f'fault{f}_max_ratio_{tag}'] = r[j]
                row[f'fault{f}_k_of_max_{tag}'] = int(used['k'][m].iloc[j]) + 1
                row[f'fault{f}_p99_ratio_{tag}'] = np.percentile(r, 99)
            row[f'fault{f}_max_increase'] = (ratio[m, -1] - ratio[m, 0]).max()
        rows.append(row)
        print(f"case{c['case']}", {k: round(v, 3) for k, v in row.items() if 'max_ratio' in k}, flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(out_csv, index=False, float_format='%.6f')
    return out


if __name__ == '__main__':
    k = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else None
    main(sys.argv[1], k)
