"""Sampling stability of the raw-response DGSA (NPV, dFST_max): 30 random 80 % subsets of the parameter sets, reclustered each time."""
import sys, io, contextlib
import numpy as np, pandas as pd
from sklearn.metrics.pairwise import euclidean_distances
G = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
sys.path.insert(0, G + 'raw/DGSA-main/src')
from dgsa.computation.kmedoids import kmedoids
from dgsa.computation.single_parameter_sensitivity import compute_single_l1norm_distance_observed_and_bootstrapped
d = pd.read_csv(G + 'processed/pre_sim_dat_files/DGSA_select_params2_dat_files/0_DGSA_select_params2_DGSA_params_responses.csv')
P = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'Zmin', 'Zmax', 'PV', 'PMax', 'AZ', 'KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C',
     'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C', 'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
L = ['S01', 'S02', 'S03', 'S04']; rng = np.random.default_rng(7); res = {}
for name, R in [('NPV', [f'npv_MMusd_L{l}' for l in L]), ('dFST_max', [f'dFST_max_L{l}' for l in L])]:
    dd = d[d[R].notna().all(1)].reset_index(drop=True); s = []
    for rep in range(30):
        i = rng.choice(len(dd), int(0.8 * len(dd)), replace=False)
        X, Y = dd.loc[i, P].to_numpy(float), dd.loc[i, R].to_numpy(float)
        with contextlib.redirect_stdout(io.StringIO()):
            cl = kmedoids(euclidean_distances(Y), 3, 5, 50, 100)
        obs, _, q = compute_single_l1norm_distance_observed_and_bootstrapped(X, cl, 1000, 0.95, rep)
        s.append((obs / q).mean(1))
    s = np.array(s)
    t = pd.DataFrame({'median': np.median(s, 0), 'p05': np.quantile(s, 0.05, 0), 'p95': np.quantile(s, 0.95, 0), 'share_above_1': (s >= 1).mean(0)}, index=P).sort_values('median', ascending=False)
    print(f'\n===== {name}: 30 subsets of {int(0.8 * len(dd))} of {len(dd)} sets'); print(t.head(8).round(2).to_string()); res[name] = t
pd.concat(res, names=['response', 'parameter']).to_csv(sys.argv[1])
