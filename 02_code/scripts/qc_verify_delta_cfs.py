"""Read-only checks of post_delta_cfs on real sr3 files.

1. Frame of the principal-direction vectors (MXSTRDIR*, MNSTRDIR*) at t0:
   max principal vertical (normal faulting), min principal horizontal at SH_azi + 90
   (clockwise from +y), with x increasing with i and y with j in the coordinate npy.
2. Sign of z (up or down): after cooling, the maximum principal stress tilts. Its
   horizontal component (along the direction away from the nearest injector) times its
   vertical component is negative above a contracting (cooled) zone and positive below
   it in a z-up frame (thermal contraction pulls the surroundings towards the cooled
   zone); a z-down frame gives the opposite signs.
3. Resolved stresses at t0 equal post_fault_slip_analysis.FSA_stress_based_per_cell
   (SH = STRESINT, Sh = STRESMNP, Sv = STRESMXP, SH_azi from the case list).
4. Sensitivity: per-fault maximum delta CFS with the reservoir layers only (5-20) and
   with z flipped.

Usage (Anaconda python, from the repo root):
    python 02_code/scripts/qc_verify_delta_cfs.py [case ...]      (default: 1 165 62)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

project_root = Path(__file__).resolve().parents[2]
sys.path.append(str(project_root / '02_code' / 'src'))
import post_delta_cfs as dc                                    # noqa: E402
from post_sr3_to_npy import sr3_to_npy                         # noqa: E402
from post_fault_slip_analysis import FSA_stress_based_per_cell  # noqa: E402

data_root = project_root / '01_data' / 'geothermal_Vienna'
################## Inputs ##############################
sim_folder = data_root / 'processed' / 'pre_sim_dat_files' / 'param_clustering_dat_files'
case_list_path = sim_folder / '0_param_clustering_case_list.csv'
coor_path = data_root / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy'
tilt_layers = {'above (2-4)': [1, 2, 3], 'below (21-22)': [20, 21]}   # 0-based k
tilt_max_distance_m = 400
################## End of Inputs #######################


def frame_checks(case, row, coor):
    props = ['TEMP'] + list(dc.PRINCIPAL_PROPERTIES)
    r, _ = sr3_to_npy(sim_folder / f'case{case}.sr3', props, dtype=np.float64)
    act0 = r['STRESMXP'][..., 0] != 0
    mx = np.stack([r[f'MXSTRDIR{a}'][..., 0][act0] for a in 'XYZ'], -1)
    mn = np.stack([r[f'MNSTRDIR{a}'][..., 0][act0] for a in 'XYZ'], -1)
    az = np.degrees(np.arctan2(mn[:, 0], mn[:, 1])) % 180
    expected = (row['SH_azi_deg'] + 90) % 180
    print(f"  t0: median |MX_z| {np.median(np.abs(mx[:, 2])):.4f}, median |MN_z| {np.median(np.abs(mn[:, 2])):.4f}, "
          f"MN azimuth {np.median(az):.2f} (expected SH_azi + 90 = {expected:.2f})")
    print(f"  grid: x along i {coor[0, 120, 10, 0]:.0f} -> {coor[100, 120, 10, 0]:.0f}, "
          f"y along j {coor[70, 0, 10, 1]:.0f} -> {coor[70, 200, 10, 1]:.0f}")

    inj = [(int(row[f'INJ{n}_I']) - 1, int(row[f'INJ{n}_J']) - 1) for n in (1, 2, 3)]
    ix = np.array([coor[i, j, 10, 0] for i, j in inj])
    iy = np.array([coor[i, j, 10, 1] for i, j in inj])
    for label, ks in tilt_layers.items():
        vals = []
        for k in ks:
            act = r['STRESMXP'][:, :, k, -1] != 0
            dx = coor[:, :, k, 0][..., None] - ix
            dy = coor[:, :, k, 1][..., None] - iy
            dist = np.hypot(dx, dy)
            n = dist.argmin(-1)[..., None]
            D = np.take_along_axis(dist, n, -1)[..., 0]
            hx = np.take_along_axis(dx, n, -1)[..., 0] / np.maximum(D, 1)
            hy = np.take_along_axis(dy, n, -1)[..., 0] / np.maximum(D, 1)
            v = [r[f'MXSTRDIR{a}'][:, :, k, -1] for a in 'XYZ']
            prod = (v[0] * hx + v[1] * hy) * v[2]
            vals.append(prod[act & (D < tilt_max_distance_m)])
        print(f"  tilt {label}: median (MX_h * MX_z) within {tilt_max_distance_m} m of an injector "
              f"{np.median(np.concatenate(vals)):+.4f}  (z up: {'-' if 'above' in label else '+'})")


def fsa_and_sensitivity(case, row, cells):
    S, active, dates = dc.read_fault_stress(sim_folder / f'case{case}.sr3', cells)
    used = cells[active].reset_index(drop=True)
    n = used[['nx', 'ny', 'nz']].to_numpy()
    res = dc.delta_cfs(S, n)
    w = np.linalg.eigvalsh(S[:, 0])
    sig, tau, _ = FSA_stress_based_per_cell(w[:, 1], w[:, 0], w[:, 2], row['SH_azi_deg'],
                                            (used['dip_azimuth_deg'].to_numpy() - 90) % 360,
                                            used['dip_deg'].to_numpy(), 0, 0.6)
    print(f"  t0 vs FSA_stress_based_per_cell: max |d sigma_n| {np.abs(res['sigma_n'][:, 0] - sig).max():.4f} kPa, "
          f"max |d tau| {np.abs(res['tau'][:, 0] - tau).max():.4f} kPa")
    F = np.diag([1.0, 1.0, -1.0])
    res_f = dc.delta_cfs(F @ S @ F, n)
    res_m = dc.delta_cfs(S, n, shear='magnitude')
    reservoir = used['k'].between(4, 19).to_numpy()
    rows = []
    for f in sorted(used['fault_id'].unique()):
        m = (used['fault_id'] == f).to_numpy()
        rows.append({'case': case, 'fault_id': f,
                     'max_dCFS_MPa': res['dcfs'][m, -1].max() / 1e3,
                     'k_of_max': int(used['k'][m].iloc[np.argmax(res['dcfs'][m, -1])]) + 1,
                     'max_dCFS_layers_5_20_MPa': res['dcfs'][m & reservoir, -1].max() / 1e3,
                     'max_dCFS_magnitude_mode_MPa': res_m['dcfs'][m, -1].max() / 1e3,
                     'max_dCFS_z_flipped_MPa': res_f['dcfs'][m, -1].max() / 1e3})
    return rows


def main(case_ids):
    cl = pd.read_csv(case_list_path)
    coor = np.load(coor_path)
    cells = dc.load_fault_cells(coor_path)
    out = []
    for case in case_ids:
        row = cl.loc[cl['case'] == case].iloc[0]
        print(f"case{case} (layout {row['layout_id']}, param {row['param_id']}, SH_azi {row['SH_azi_deg']})")
        frame_checks(case, row, coor)
        out += fsa_and_sensitivity(case, row, cells)
    print(pd.DataFrame(out).round(4).to_string(index=False))


if __name__ == '__main__':
    main([int(c) for c in sys.argv[1:]] or [1, 165, 62])
