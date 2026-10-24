"""Physical effect of the SH azimuth on dFST: rotate the initial stress about the vertical axis,
keep the simulated stress change (linear-elastic rock: the change does not depend on the initial
stress), and recompute the max dFST per fault. Compare with the spread across parameter sets."""
import sys
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, rankdata

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
sys.path.insert(0, str(repo / '02_code/src'))
from post_delta_cfs import load_fault_cells, read_fault_stress
from post_delta_fst import fault_stress_ratio
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files'
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
cells = load_fault_cells(repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy')
cl = pd.read_csv(D / '0_DGSA_select_params_case_list.csv')
t = pd.read_csv(D / '0_DGSA_select_params_DGSA_params_responses.csv')

def rot_z(deg):
    a = np.radians(deg); c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])

rows = []
cases = [int(cl.loc[(cl.layout_id == lay) & (cl.param_id == p), 'case'].item())
         for lay, p in (('S01', 2), ('S01', 120), ('S02', 57), ('S03', 2), ('S04', 120))]
for case in cases:
    azi = cl.loc[cl.case == case, 'SH_azi_deg'].item()
    S, active, dates = read_fault_stress(D / f'case{case}.sr3', cells, n_retries=3)
    used = cells[active].reset_index(drop=True); n = used[['nx', 'ny', 'nz']].to_numpy()
    S0, dS = S[:, 0], S[:, -1] - S[:, 0]
    for target in (158.0, 163.0, 168.0, 173.0, 178.0):
        # azimuth clockwise from north = rotation by -(target - azi) about z in (east, north, up)
        R = rot_z(-(target - azi))
        S0r = np.einsum('ab,cbd,ed->cae', R, S0, R)
        St = np.stack([S0r, S0r + dS], axis=1)
        fst, _, _ = fault_stress_ratio(St, n)
        d = fst[:, 1] - fst[:, 0]
        row = dict(case=case, layout=cl.loc[cl.case == case, 'layout_id'].item(), SH_azi_sampled=azi, SH_azi_test=target)
        for f in sorted(used.fault_id.unique()):
            m = (used.fault_id == f).to_numpy()
            row[f'fault{f}_max_dFST'] = np.nanmax(d[m]); row[f'fault{f}_max_FST0'] = np.nanmax(fst[m, 0])
        row['max_dFST'] = max(row['fault0_max_dFST'], row['fault1_max_dFST'])
        rows.append(row)
    print(case, 'done', flush=True)
r = pd.DataFrame(rows); r.to_csv(out / 'dfst_vs_rotated_SH_azi.csv', index=False)
pd.set_option('display.width', 200)
print(r.round(4).to_string(index=False))
print('\nphysical effect: change of max dFST from 158 to 178 deg, relative to the case value at its own azimuth')
for case, g in r.groupby('case'):
    g = g.set_index('SH_azi_test')
    own = np.interp(g.SH_azi_sampled.iloc[0], g.index, g.max_dFST)
    print(f"  case{case} ({g.layout.iloc[0]}): max dFST {g.max_dFST.min():.4f}-{g.max_dFST.max():.4f}, "
          f"range = {100 * (g.max_dFST.max() - g.max_dFST.min()) / own:.0f}% of its value; "
          f"direction: {'increases' if g.max_dFST.iloc[-1] > g.max_dFST.iloc[0] else 'decreases'} with azimuth")
print('\nfor comparison, spread across the 200 parameter sets (P10-P90 / median) of max dFST:')
for lay in ['S01', 'S02', 'S03', 'S04']:
    v = t[f'dFST_max_L{lay}'].dropna()
    print(f"  {lay}: {(v.quantile(.9) - v.quantile(.1)) / v.median() * 100:.0f}%; "
          f"Spearman with SH_azi {spearmanr(t.SH_azi_deg[v.index], v)[0]:+.2f}")
