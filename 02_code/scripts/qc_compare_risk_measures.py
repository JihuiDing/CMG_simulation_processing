"""Read-only: how well do 20 weighted representatives estimate the mean, P80, P90 and CVaR70/80/90 of
the max-over-faults delta CFS (per layout and the layout difference), against random subsets?
Uses 03_results/2026-10-14_representative_sets/0_param_clustering_params_responses.csv.

Usage (Anaconda python, from the repo root):  python 02_code/scripts/qc_compare_risk_measures.py
"""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, '02_code/src')
import post_representative_sets as rs

R = '03_results/2026-10-14_representative_sets/'
df = pd.read_csv(R + '0_param_clustering_params_responses.csv')
cols = rs.response_columns(df, [1, 2], rs.OBJECTIVES)


def cvar(x, w, alpha):
    """Weighted mean of the highest values holding (1 - alpha) of the weight."""
    o = np.argsort(x)[::-1]
    x, w = np.asarray(x, float)[o], np.asarray(w, float)[o] / np.sum(w)
    tail = 1 - alpha
    take = np.clip(tail - (np.cumsum(w) - w), 0, w)        # weight of each value inside the tail
    return float(np.sum(x * take) / tail)


measures = {
    'mean': lambda x, w: np.average(x, weights=w),
    'P80': lambda x, w: rs.weighted_quantile(x, 0.8, w),
    'P90': lambda x, w: rs.weighted_quantile(x, 0.9, w),
    'CVaR70': lambda x, w: cvar(x, w, 0.7),
    'CVaR80': lambda x, w: cvar(x, w, 0.8),
    'CVaR90': lambda x, w: cvar(x, w, 0.9),
}


def errors(idx, w):
    out = {}
    for name, f in measures.items():
        full = {l: f(df[f'dCFS_max_MPa_L{l}'].to_numpy(), np.ones(len(df))) for l in (1, 2)}
        sub = {l: f(df[f'dCFS_max_MPa_L{l}'].to_numpy()[idx], w) for l in (1, 2)}
        sd = {l: df[f'dCFS_max_MPa_L{l}'].std() for l in (1, 2)}
        sd_d = (df['dCFS_max_MPa_L2'] - df['dCFS_max_MPa_L1']).std()
        out[name] = {'L1': abs(sub[1] - full[1]) / sd[1], 'L2': abs(sub[2] - full[2]) / sd[2],
                     'diff': abs((sub[2] - sub[1]) - (full[2] - full[1])) / sd_d,
                     'value_L1': full[1], 'value_L2': full[2]}
    return out


# representatives from several clustering solutions (k-medoids and k-means, 10 seeds each)
rows = []
for method in ('kmedoids', 'kmeans'):
    for s in range(10):
        reps, _, _ = rs.cluster_representatives(df, cols, 20, method=method, random_state=s)
        idx = df.index[df.param_id.isin(reps.param_id)].to_numpy()
        w = reps.set_index('param_id').loc[df.param_id[idx], 'weight'].to_numpy()
        for m, e in errors(idx, w).items():
            rows.append({'source': 'clustered', 'measure': m, **e})
rng = np.random.default_rng(0)
for _ in range(500):
    idx = rng.choice(len(df), 20, replace=False)
    for m, e in errors(idx, np.ones(20)).items():
        rows.append({'source': 'random', 'measure': m, **e})
r = pd.DataFrame(rows)
t = r.groupby(['measure', 'source'])[['L1', 'L2', 'diff']].median().unstack('source').round(3)
vals = r[r.source == 'random'].groupby('measure')[['value_L1', 'value_L2']].first().round(3)
order = list(measures)
print('median |error| / std (clustered: over 20 solutions; random: over 500 draws)')
print(t.loc[order].to_string())
print('\nensemble values (MPa):')
print(vals.loc[order].to_string())
# which layout is better under each measure (ensemble): sign of L2 - L1
print('\nensemble L2 - L1 (MPa):', {m: round(vals.loc[m, 'value_L2'] - vals.loc[m, 'value_L1'], 3) for m in order})
print('correlation of per-set max dCFS with NPV, L1 / L2:',
      round(df[['dCFS_max_MPa_L1', 'npv_MMusd_L1']].corr().iloc[0, 1], 2), '/',
      round(df[['dCFS_max_MPa_L2', 'npv_MMusd_L2']].corr().iloc[0, 1], 2))
