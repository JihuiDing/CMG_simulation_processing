"""Recompute the human's raw-response DGSA charts (NPV and dFST_max, all layouts, params2) with the DGSA package, plus robustness checks."""
import sys, io, contextlib
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics.pairwise import euclidean_distances
G = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
sys.path.insert(0, G + 'raw/DGSA-main/src')
from dgsa.computation.kmedoids import kmedoids
from dgsa.computation.single_parameter_sensitivity import compute_single_l1norm_distance_observed_and_bootstrapped
d = pd.read_csv(G + 'processed/pre_sim_dat_files/DGSA_select_params2_dat_files/0_DGSA_select_params2_DGSA_params_responses.csv')
P = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'Zmin', 'Zmax', 'PV', 'PMax', 'AZ', 'KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C',
     'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C', 'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
L = ['S01', 'S02', 'S03', 'S04']


def cluster(Y, k=3, seed=100):
    with contextlib.redirect_stdout(io.StringIO()):
        return kmedoids(euclidean_distances(Y), k, 5, 50, seed)


def sens(X, cl, alpha=0.95, boot_seed=100):
    obs, _, q = compute_single_l1norm_distance_observed_and_bootstrapped(X, cl, 3000, alpha, boot_seed)
    return (obs / q).mean(1)


out = {}
for name, R in [('NPV', [f'npv_MMusd_L{l}' for l in L]), ('dFST_max', [f'dFST_max_L{l}' for l in L])]:
    ok = d[R].notna().all(1); X = d.loc[ok, P].to_numpy(float); Y = d.loc[ok, R].to_numpy(float)
    cl = cluster(Y)
    t = pd.DataFrame({'a0.95': sens(X, cl), 'a0.91': sens(X, cl, 0.91), 'a0.99': sens(X, cl, 0.99)}, index=P)
    t['boot_seed_range'] = [f'{lo:.2f}-{hi:.2f}' for lo, hi in zip(*np.array([sens(X, cl, boot_seed=s) for s in (1, 2, 3, 4, 5)]).T[[0]].repeat(2, 0))] if False else ''
    bs = np.array([sens(X, cl, boot_seed=s) for s in (1, 2, 3, 4, 5)])
    t['boot_seeds_min'], t['boot_seeds_max'] = bs.min(0), bs.max(0)
    for k in (2, 4, 5):
        t[f'k={k}'] = sens(X, cluster(Y, k))
    t['spearman_mean_over_layouts'] = [np.mean([spearmanr(d.loc[ok, p], d.loc[ok, r])[0] for r in R]) for p in P]
    t = t.drop(columns='boot_seed_range').sort_values('a0.95', ascending=False)
    print(f'\n===== {name}: {ok.sum()} parameter sets, raw responses {R}; cluster sizes {cl["n_points"]}; cluster medians:')
    print(pd.DataFrame(Y).groupby(cl['cluster_assignments']).median().round(4).set_axis(R, axis=1).to_string())
    print(t.round(2).to_string())
    out[name] = t
pd.concat(out, names=['response', 'parameter']).to_csv(sys.argv[1])
