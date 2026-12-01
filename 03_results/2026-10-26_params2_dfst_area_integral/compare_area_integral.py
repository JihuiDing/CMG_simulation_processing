"""Does the area-integrated dFST (I0 + I1, layers 2-22) change the layout ranking and the DGSA sensitivity relative to the max dFST?"""
import sys, io, contextlib, itertools
import numpy as np, pandas as pd
from scipy.stats import spearmanr, kendalltau
from sklearn.metrics.pairwise import euclidean_distances
G = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
sys.path.insert(0, G + 'raw/DGSA-main/src')
from dgsa.computation.kmedoids import kmedoids
from dgsa.computation.single_parameter_sensitivity import compute_single_l1norm_distance_observed_and_bootstrapped
D = G + 'processed/pre_sim_dat_files/DGSA_select_params2_dat_files/'
S = sys.argv[1]
ai = pd.read_csv(S + '/params2_area_integral.csv')
fst = pd.read_csv(D + '0_DGSA_select_params2_dFST_summary.csv')[['case', 'layout_id', 'param_id', 'max_dFST', 'fault0_max_dFST', 'fault1_max_dFST', 'fault0_dFST_ijk', 'fault1_dFST_ijk']]
z = fst.merge(ai, on='case'); L = ['S01', 'S02', 'S03', 'S04']
print(f'{len(z)} runs with both metrics')
# 0. consistency with the existing csv
for f in (0, 1):
    k = z[f'fault{f}_dFST_ijk'].str.split('-').str[2].astype(int); inner = (k > 1) & (k < 23)
    print(f'0. fault{f}: max dFST (layers 2-22) equals the csv max where that max is in layers 2-22: max |diff| {np.abs(z.loc[inner, f"max_dFST{f}_k2_22"] - z.loc[inner, f"fault{f}_max_dFST"]).max():.1e};',
          f'csv max in k1/k23 in {(~inner).mean() * 100:.0f} % of runs')
z['max_dFST_k2_22'] = z[['max_dFST0_k2_22', 'max_dFST1_k2_22']].max(1)
M = {'max dFST (all layers, current)': 'max_dFST', 'max dFST (layers 2-22)': 'max_dFST_k2_22', 'I0 + I1 (layers 2-22)': 'I_sum_km2'}
# 1. agreement across runs
print('\n1. Spearman across all runs / mean within layout:')
for a, b in itertools.combinations(M, 2):
    within = np.mean([spearmanr(g[M[a]], g[M[b]])[0] for _, g in z.groupby('layout_id')])
    print(f'   {a} vs {b}: {spearmanr(z[M[a]], z[M[b]])[0]:.2f} / {within:.2f}')
print('   fault0 share of I0 + I1 by layout (median):', z.assign(s=z.I0_km2 / z.I_sum_km2).groupby('layout_id').s.median().round(2).to_dict())
# 2. layout ranking
print('\n2. layout statistics (mean, P90) and the best layout per parameter set (lowest value):')
W = {}
for lab, col in M.items():
    w = z.pivot(index='param_id', columns='layout_id', values=col).dropna(); W[lab] = w
    stats = ', '.join(f'{l} {w[l].mean():.4g}/{w[l].quantile(0.9):.4g}' for l in L)
    best = w.idxmin(1).value_counts(normalize=True).round(2).to_dict()
    Y = w.to_numpy(); g = Y.mean(); n_, m_ = Y.shape
    sl, ss = n_ * ((Y.mean(0) - g) ** 2).sum(), m_ * ((Y.mean(1) - g) ** 2).sum(); st = ((Y - g) ** 2).sum()
    print(f'   {lab}: {stats}\n      order of means {list(w.mean().sort_values().index)}; best per set {best}; variance shares layout {sl/st:.2f}, set {ss/st:.2f}, interaction {(st-sl-ss)/st:.2f}')
a, b = W['max dFST (all layers, current)'], W['I0 + I1 (layers 2-22)']
idx = a.index.intersection(b.index)
tau = [kendalltau(a.loc[i, L], b.loc[i, L])[0] for i in idx]
print(f'   same best layout (current max vs I) in {(a.loc[idx].idxmin(1) == b.loc[idx].idxmin(1)).mean() * 100:.0f} % of sets; Kendall tau of the 4-layout order per set: median {np.median(tau):.2f}, share with identical order {np.mean(np.isclose(tau, 1)) * 100:.0f} %')
# 3. DGSA, human settings, raw responses of the 4 layouts
d = pd.read_csv(D + '0_DGSA_select_params2_DGSA_params_responses.csv')
P = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'Zmin', 'Zmax', 'PV', 'PMax', 'AZ', 'KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C',
     'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C', 'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
rng = np.random.default_rng(7)


def dgsa(X, Y, draws=3000, seed=100):
    with contextlib.redirect_stdout(io.StringIO()):
        cl = kmedoids(euclidean_distances(Y), 3, 5, 50, 100)
    o, _, q = compute_single_l1norm_distance_observed_and_bootstrapped(X, cl, draws, 0.95, seed)
    return (o / q).mean(1)


res = {}
for lab, col in M.items():
    w = z.pivot(index='param_id', columns='layout_id', values=col).dropna()
    dd = d.set_index('param_id').loc[w.index]; X = dd[P].to_numpy(float); Y = w[L].to_numpy(float)
    s = pd.Series(dgsa(X, Y), index=P)
    sub = np.array([dgsa(X[i], Y[i], 1000, r) for r, i in enumerate(rng.choice(len(X), int(0.8 * len(X)), replace=False) for _ in range(30))])
    res[lab] = s; res[lab + ' | share of 80% subsets >= 1'] = pd.Series((sub >= 1).mean(0), index=P)
    print(f'\n3. DGSA on {lab} ({len(w)} sets, raw, k=3): ' + ', '.join(f'{p} {v:.2f}' for p, v in s.sort_values(ascending=False).head(7).items()))
    print('   share of 30 subsets (80 %) >= 1: ' + ', '.join(f'{p} {v:.2f}' for p, v in res[lab + ' | share of 80% subsets >= 1'].sort_values(ascending=False).head(6).items()))
t = pd.DataFrame(res); t.to_csv(S + '/area_integral_dgsa.csv')
print('\nside by side (value, rank):')
vals = t[[c for c in t if '|' not in c]]; rk = vals.rank(ascending=False).astype(int)
top = vals.max(1).sort_values(ascending=False).index[:10]
print(pd.DataFrame({c: vals.loc[top, c].round(2).astype(str) + ' (' + rk.loc[top, c].astype(str) + ')' for c in vals}).to_string())
z.to_csv(S + '/params2_area_integral_joined.csv', index=False)
