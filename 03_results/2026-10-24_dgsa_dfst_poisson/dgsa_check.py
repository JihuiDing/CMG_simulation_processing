"""Own DGSA (k-medoids on response distances, L1 CDF distance / bootstrap 95 % quantile) on the params2 dFST responses."""
import numpy as np, pandas as pd
from scipy.spatial.distance import cdist
D = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params2_dat_files/'
d = pd.read_csv(D + '0_DGSA_select_params2_DGSA_params_responses.csv')
P = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'Zmin', 'Zmax', 'PV', 'PMax', 'AZ', 'KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C',
     'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C', 'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
rng = np.random.default_rng(0)


def kmedoids(Dm, k, n_init=20):
    best = None
    for _ in range(n_init):
        med = rng.choice(len(Dm), k, replace=False)
        for _ in range(100):
            lab = Dm[:, med].argmin(1)
            new = np.array([np.where(lab == j)[0][Dm[np.ix_(lab == j, lab == j)].sum(1).argmin()] for j in range(k)])
            if set(new) == set(med): break
            med = new
        cost = Dm[np.arange(len(Dm)), med[lab]].sum()
        if best is None or cost < best[0]: best = (cost, lab)
    return best[1]


def cdf_l1(x, sub, grid):
    return np.abs((x[:, None] <= grid).mean(0) - (sub[:, None] <= grid).mean(0)).sum() / len(grid)


def dgsa(X, Y, k=3, nb=2000):
    Dm = cdist(Y, Y); lab = kmedoids(Dm, k)
    out = {}
    for p in X.columns:
        x = X[p].to_numpy(); grid = np.quantile(x, np.linspace(0.01, 0.99, 99))
        s = []
        for j in range(k):
            n = (lab == j).sum(); obs = cdf_l1(x, x[lab == j], grid)
            boot = [cdf_l1(x, x[rng.choice(len(x), n, replace=False)], grid) for _ in range(nb)]
            s.append(obs / np.quantile(boot, 0.95))
        out[p] = max(s)
    return pd.Series(out).sort_values(ascending=False), np.bincount(lab)


for name, cols in [('dFST_max per layout (4)', [f'dFST_max_LS0{i}' for i in range(1, 5)]),
                   ('dFST fault0+fault1 per layout (8)', [f'dFST_fault{f}_LS0{i}' for i in range(1, 5) for f in (0, 1)])]:
    ok = d[cols].notna().all(1)
    Y = d.loc[ok, cols].to_numpy()
    for scale in ('raw', 'standardized'):
        Ys = Y if scale == 'raw' else (Y - Y.mean(0)) / Y.std(0)
        s, sizes = dgsa(d.loc[ok, P], Ys)
        print(f'\n{name}, {scale}, n={ok.sum()}, cluster sizes {sizes}:')
        print('  ' + ', '.join(f'{p} {v:.2f}' for p, v in s.head(8).items()), '| THEXP', round(s['THEXPCOEF_1/C'], 2))
