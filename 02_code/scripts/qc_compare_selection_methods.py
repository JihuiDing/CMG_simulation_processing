"""Compare ways of selecting n representative parameter sets for a two-objective (NSGA-II) optimization.

Read-only. Input: 0_<name_prefix>_params_responses.csv (post4_select_representative_sets.ipynb).

Objectives per layout, aggregated over the parameter sets:
  NPV                  : mean
  max dCFS (max over faults per set): mean, P90, max
For each selection method (k-means / Ward / k-medoids, clustered on the 'both' responses; and
random subsets), the objective values from the representatives (cluster weights, and equal
weights) are compared with those of the whole ensemble, together with the difference
between the two layouts (what an optimizer compares). Errors are in units of the ensemble
std of the response (for the difference: of the per-set difference).

Usage (Anaconda python, from the repo root):
    python 02_code/scripts/qc_compare_selection_methods.py [params_responses.csv]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cluster import AgglomerativeClustering, KMeans
from threadpoolctl import threadpool_limits

project_root = Path(__file__).resolve().parents[2]
sys.path.append(str(project_root / '02_code' / 'src'))
import post_representative_sets as rs  # noqa: E402

################## Inputs ##############################
default_path = (project_root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files'
                / 'param_clustering_dat_files' / '0_param_clustering_params_responses.csv')
n_sets = 20
layouts = (1, 2)
n_random = 1000
seeds = range(10)
################## End of Inputs #######################


def objectives(npv, dcfs, w):
    """Aggregated objectives of one layout from per-set values and weights."""
    return {'npv_mean': np.average(npv, weights=w),
            'dcfs_mean': np.average(dcfs, weights=w),
            'dcfs_p90': rs.weighted_quantile(dcfs, 0.9, w),
            'dcfs_max': np.max(dcfs)}


def evaluate(df, idx, w):
    """Objective errors (/ ensemble std) per layout and for the layout difference."""
    out = {}
    per = {}
    for lay in layouts:
        npv, dc = df[f'npv_MMusd_L{lay}'].to_numpy(), df[f'dcfs_L{lay}'].to_numpy()
        full = objectives(npv, dc, np.ones(len(df)))
        sub = objectives(npv[idx], dc[idx], w)
        per[lay] = (full, sub)
        for k in full:
            sd = npv.std() if k.startswith('npv') else dc.std()
            out[f'{k}_L{lay}'] = (sub[k] - full[k]) / sd
    a, b = layouts
    for k in per[a][0]:
        col = 'npv_MMusd' if k.startswith('npv') else 'dcfs'
        sd = (df[f'{col}_L{b}'] - df[f'{col}_L{a}']).std()
        out[f'{k}_diff'] = ((per[b][1][k] - per[a][1][k]) - (per[b][0][k] - per[a][0][k])) / sd
    return out


def reps_from_labels(X, labels):
    """Member closest to each cluster mean; weight = cluster size / n."""
    idx, w = [], []
    for k in np.unique(labels):
        m = np.flatnonzero(labels == k)
        c = X[m].mean(axis=0)
        idx.append(m[np.argmin(np.linalg.norm(X[m] - c, axis=1))])
        w.append(len(m) / len(X))
    return np.array(idx), np.array(w)


def kmedoids(X, k, seed):
    """PAM-style k-medoids: greedy build from a random start, then best-improvement swaps."""
    rng = np.random.default_rng(seed)
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    med = list(rng.choice(len(X), k, replace=False))
    cost = D[:, med].min(axis=1).sum()
    improved = True
    while improved:
        improved = False
        for i in range(k):
            for h in range(len(X)):
                if h in med:
                    continue
                trial = med.copy()
                trial[i] = h
                c = D[:, trial].min(axis=1).sum()
                if c < cost - 1e-12:
                    med, cost, improved = trial, c, True
    labels = np.argmin(D[:, med], axis=1)
    return np.array(med), np.bincount(labels, minlength=k) / len(X)


def main(path):
    df = pd.read_csv(path)
    for lay in layouts:
        df[f'dcfs_L{lay}'] = df[[c for c in df if c.startswith('dCFS_') and c.endswith(f'_L{lay}')]].max(axis=1)
    cols6 = rs.response_columns(df, layouts, ('npv', 'dCFS_faults'))
    cols_obj = [f'{r}_L{l}' for l in layouts for r in ('npv_MMusd', 'dcfs')]
    feature_sets = {          # name -> (columns, columns to log10)
        '6 features': (cols6, ()),
        '6 features, log dCFS': (cols6, tuple(c for c in cols6 if c.startswith('dCFS'))),
        'objectives': (cols_obj, ()),
        'objectives, log dCFS': (cols_obj, tuple(c for c in cols_obj if c.startswith('dcfs'))),
    }
    rows = []
    for fname, (cols, logs) in feature_sets.items():
        X = rs.scaled_features(df, cols, log_columns=logs)
        with threadpool_limits(1):
            for s in seeds:
                km = KMeans(n_sets, n_init=100, random_state=s).fit(X)
                rows.append((f'k-means | {fname}', s, *reps_from_labels(X, km.labels_)))
                rows.append((f'k-medoids | {fname}', s, *kmedoids(X, n_sets, s)))
        ward = AgglomerativeClustering(n_clusters=n_sets, linkage='ward').fit(X)
        rows.append((f'ward | {fname}', 0, *reps_from_labels(X, ward.labels_)))
    res = []
    for method, s, idx, w in rows:
        for wname, ww in (('cluster weights', w), ('equal weights', np.ones_like(w))):
            res.append({'method': method, 'seed': s, 'weights': wname, **evaluate(df, idx, ww)})
    rng = np.random.default_rng(0)
    for s in range(n_random):
        idx = rng.choice(len(df), n_sets, replace=False)
        res.append({'method': 'random', 'seed': s, 'weights': 'equal weights',
                    **evaluate(df, idx, np.ones(n_sets))})
    res = pd.DataFrame(res)
    keys = [c for c in res if c not in ('method', 'seed', 'weights')]
    summary = (res.assign(**{k: res[k].abs() for k in keys})
               .groupby(['method', 'weights'])[keys].median().round(3))
    pd.set_option('display.width', 250)
    print('median over seeds (random: over draws) of |error| / std')
    for w in ('cluster weights', 'equal weights'):
        print(f'\n--- {w} ---')
        print(summary.xs(w, level='weights').to_string())
    # one-line score per method: mean over the mean/P90 objectives and their layout differences
    score_keys = [k for k in keys if '_max' not in k]
    score = (res.assign(**{k: res[k].abs() for k in score_keys})
             .groupby(['method', 'weights'])[score_keys].median().mean(axis=1).round(3))
    print('\nscore = mean of the median |error| over mean NPV, mean and P90 dCFS (both layouts and the difference):')
    print(score.sort_values().to_string())
    return res


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else default_path)
