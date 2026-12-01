"""DGSA with the layout as a parameter: one row per simulation (parameter set x layout), scalar raw response, DGSA package settings."""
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
L = ['S01', 'S02', 'S03', 'S04']; rng = np.random.default_rng(100)


def cluster(Y, k=3):
    with contextlib.redirect_stdout(io.StringIO()):
        return kmedoids(euclidean_distances(Y), k, 5, 50, 100)


def sens(X, cl, draws=3000):
    obs, _, q = compute_single_l1norm_distance_observed_and_bootstrapped(X, cl, draws, 0.95, 100)
    return (obs / q).mean(1)


def categorical_sens(codes, cl, draws=3000):
    """Order-free version for a categorical parameter: total-variation distance of the cluster's category shares from the
    overall shares, divided by the 95 % quantile of the same distance for random groups of the cluster size; mean over clusters."""
    cats = np.unique(codes); prior = np.array([(codes == c).mean() for c in cats]); s = []
    tv = lambda x: 0.5 * np.abs(np.array([(x == c).mean() for c in cats]) - prior).sum()
    for j, n in enumerate(cl['n_points']):
        boot = [tv(codes[rng.choice(len(codes), n, replace=False)]) for _ in range(draws)]
        s.append(tv(codes[cl['cluster_assignments'] == j]) / np.quantile(boot, 0.95))
    return np.mean(s)


out = {}
for name, pre in [('NPV', 'npv_MMusd'), ('dFST_max', 'dFST_max')]:
    long = pd.concat([d[P].assign(layout=i + 1, layout_id=l, y=d[f'{pre}_L{l}']) for i, l in enumerate(L)]).dropna(subset=['y']).reset_index(drop=True)
    Y = long[['y']].to_numpy(float); cl = cluster(Y)
    print(f'\n===== {name}: {len(long)} simulations (stacked), clusters {cl["n_points"]}')
    comp = pd.crosstab(cl['cluster_assignments'], long.layout_id); comp['median response'] = long.groupby(cl['cluster_assignments']).y.median().round(4)
    print(comp.to_string())
    X = long[P + ['layout']].to_numpy(float); s = pd.Series(sens(X, cl), index=P + ['layout'])
    order = long.groupby('layout').y.median().sort_values().index      # codes ordered by median response
    remap = {old: new + 1 for new, old in enumerate(order)}
    alt = {'layout code by median response': long.layout.map(remap), 'layout code 3,1,4,2': long.layout.map({1: 3, 2: 1, 3: 4, 4: 2})}
    for lab, codes in alt.items():
        X2 = X.copy(); X2[:, -1] = codes; s[lab] = sens(X2, cl)[-1]
    s['layout (categorical, order-free)'] = categorical_sens(long.layout.to_numpy(), cl)
    print(s.sort_values(ascending=False).head(10).round(2).to_string())
    per = {}
    for l in L:
        g = long[long.layout_id == l]; per[l] = pd.Series(sens(g[P].to_numpy(float), cluster(g[['y']].to_numpy(float)), 1000), index=P)
    per = pd.DataFrame(per); top = per.max(1).sort_values(ascending=False).index[:8]
    print(f'per-layout DGSA ({name}, scalar response of that layout):'); print(per.loc[top].round(2).to_string())
    out[name] = pd.concat([s.rename('stacked'), per], axis=1)
pd.concat(out, names=['response', 'parameter']).to_csv(sys.argv[1])
