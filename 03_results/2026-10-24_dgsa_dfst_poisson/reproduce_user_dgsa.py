"""Reproduce the human's DGSA (Stanford-Mineral-X DGSA package, raw/DGSA-main) on dFST_max of all layouts, then vary one setting at a time."""
import sys, io, contextlib
import numpy as np, pandas as pd
from sklearn.metrics.pairwise import euclidean_distances
from sklearn.preprocessing import MinMaxScaler
G = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
sys.path.insert(0, G + 'raw/DGSA-main/src')
from dgsa.computation.kmedoids import kmedoids
from dgsa.computation.single_parameter_sensitivity import single_parameter_sensitivity, compute_single_l1norm_distance_observed_and_bootstrapped

prefix = sys.argv[1] if len(sys.argv) > 1 else 'DGSA_select_params2'
d = pd.read_csv(G + f'processed/pre_sim_dat_files/{prefix}_dat_files/0_{prefix}_DGSA_params_responses.csv')
P = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'Zmin', 'Zmax', 'PV', 'PMax', 'AZ', 'KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C',
     'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C', 'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
R = [f'dFST_max_LS0{i}' for i in range(1, 5)]
ok = d[R].notna().all(1); X = d.loc[ok, P].to_numpy(float); Y = d.loc[ok, R].to_numpy(float)
def quiet(f, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a, **k)


def run(Yd, seed=100, n_clusters=3, agg='mean', alpha=0.95):
    cl = quiet(kmedoids, distance_matrix=euclidean_distances(Yd), n_clusters=n_clusters, n_rep=5, max_iterations=50, random_seed=seed)
    obs, boot, q = compute_single_l1norm_distance_observed_and_bootstrapped(X, cl, 3000, alpha, 100)
    s = obs / q
    return pd.Series(s.mean(1) if agg == 'mean' else s.max(1), index=P), cl['n_points'], s


Ymm = MinMaxScaler().fit_transform(Y)
base, sizes, by_cl = run(Ymm)
print(f'{prefix}: {ok.sum()} parameter sets, responses {R}')
print(f'\nA. human settings (MinMax, k-medoids k=3 n_rep=5 seed 100, quantile L1, mean over clusters, alpha 0.95, 3000 draws); cluster sizes {sizes}')
print(base.sort_values(ascending=False).round(2).to_string())
print('\nper cluster (PR, THEXP, P_mean):'); print(pd.DataFrame(by_cl, index=P).loc[['PR', 'THEXPCOEF_1/C', 'P_mean']].round(2).to_string())
lo, hi = run(Ymm, alpha=0.91)[0], run(Ymm, alpha=0.99)[0]
print('CI (alpha 0.91 / 0.99): PR', round(lo['PR'], 2), round(hi['PR'], 2), '| THEXP', round(lo['THEXPCOEF_1/C'], 2), round(hi['THEXPCOEF_1/C'], 2))

rows = {}
rows['A human'] = base
rows['B max over clusters'] = run(Ymm, agg='max')[0]
rows['C raw responses'] = run(Y)[0]
rows['D standardized (z)'] = run((Y - Y.mean(0)) / Y.std(0))[0]
for s in (1, 2, 3, 4, 5):
    rows[f'E clustering seed {s}'] = run(Ymm, seed=s)[0]
for k in (2, 4):
    rows[f'F k={k}'] = run(Ymm, n_clusters=k)[0]
t = pd.DataFrame(rows).T
rank = t.rank(axis=1, ascending=False)
cols = ['P_mean', 'PR', 'THEXPCOEF_1/C', 'Temp_grad', 'E_kPa']
print('\nsensitivity (rank) of selected parameters under each variant:')
print(pd.concat({c: t[c].round(2).astype(str) + ' (' + rank[c].astype(int).astype(str) + ')' for c in cols}, axis=1).to_string())
t.to_csv(sys.argv[2] if len(sys.argv) > 2 else 'variants.csv')
