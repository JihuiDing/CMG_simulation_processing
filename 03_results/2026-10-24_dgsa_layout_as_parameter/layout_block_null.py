"""Stacked DGSA (parameter set x layout) with a null that respects the design: each parameter set appears in 4 layouts.
- 22 parameters: permute whole parameter sets (all 4 copies move together), clusters fixed.
- layout: permute the layout labels within each parameter set.
Score = observed L1 / 95 % quantile of the permutation L1, mean over clusters (as the DGSA package; quantile L1 for continuous
parameters, total-variation distance of the layout shares for the layout). Compared with the package's row-wise bootstrap."""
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
L = ['S01', 'S02', 'S03', 'S04']; rng = np.random.default_rng(100); NP = 2000; qg = np.linspace(0.01, 0.99, 99)
rows = []
for name, pre in [('NPV', 'npv_MMusd'), ('dFST_max', 'dFST_max')]:
    long = pd.concat([pd.DataFrame({'set': np.arange(len(d)), 'layout': i, 'y': d[f'{pre}_L{l}']}) for i, l in enumerate(L)]).dropna().reset_index(drop=True)
    with contextlib.redirect_stdout(io.StringIO()):
        cl = kmedoids(euclidean_distances(long[['y']].to_numpy()), 3, 5, 50, 100)
    lab = cl['cluster_assignments']; K = len(cl['n_points'])
    V = d[P].to_numpy(float)                                   # parameter values per set
    Xs = V[long.set.to_numpy()]; prior = np.quantile(Xs, qg, axis=0)

    def l1(X):                                                 # (K, n_params)
        return np.array([np.abs(np.quantile(X[lab == k], qg, axis=0) - prior).sum(0) for k in range(K)])
    obs = l1(Xs)
    null = np.array([l1(V[rng.permutation(len(V))][long.set.to_numpy()]) for _ in range(NP)])   # whole sets permuted
    block = (obs / np.quantile(null, 0.95, axis=0)).mean(0)
    with contextlib.redirect_stdout(io.StringIO()):
        o2, _, q2 = compute_single_l1norm_distance_observed_and_bootstrapped(Xs, cl, 3000, 0.95, 100)
    rowwise = (o2 / q2).mean(1)
    # layout: TV distance of layout shares; null = layouts shuffled within each parameter set
    lay = long.layout.to_numpy(); sh = np.bincount(lay, minlength=4) / len(lay)
    tv = lambda la: np.array([0.5 * np.abs(np.bincount(la[lab == k], minlength=4) / (lab == k).sum() - sh).sum() for k in range(K)])
    grp = [np.where(long.set.to_numpy() == s)[0] for s in np.unique(long.set)]

    def shuffle_within():
        la = lay.copy()
        for g in grp: la[g] = rng.permutation(la[g])
        return la
    lay_null = np.array([tv(shuffle_within()) for _ in range(NP)])
    lay_score = (tv(lay) / np.quantile(lay_null, 0.95, axis=0)).mean()
    t = pd.DataFrame({'block_permutation': np.append(block, lay_score), 'package_rowwise_bootstrap': np.append(rowwise, np.nan)}, index=P + ['layout'])
    t = t.sort_values('block_permutation', ascending=False)
    print(f'\n===== {name}: {len(long)} simulations, clusters {cl["n_points"]}'); print(t.head(8).round(2).to_string())
    rows.append(t.assign(response=name))
pd.concat(rows).to_csv(sys.argv[1])
