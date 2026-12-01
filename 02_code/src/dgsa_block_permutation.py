"""
Single-parameter DGSA (L1 norm) with a permutation null that respects a stacked design.

The DGSA package (raw/DGSA-main, Stanford Mineral-X) builds the null of each cluster by drawing
n_k rows at random from all rows, so it assumes the rows are independent. When every parameter
set is simulated in several layouts (one row per simulation), the copies of a set are not
independent: they share all sampled parameters and tend to fall in the same cluster, which
makes the row-wise null too narrow and the sensitivities too high.

Here each column is permuted at the level at which it was randomized, with the clusters fixed:
  - set-level columns (the sampled parameters): whole parameter sets are permuted, so all
    copies of a set move together;
  - within-set columns (the layout indicators): the values are shuffled among the rows of
    each set, so every set keeps its own layouts.
The observed L1 distance (99 quantiles, 0.01-0.99, as in the package) is divided by the alpha
quantile of the null distances, per cluster, and averaged over the clusters. The result has
the structure of the package's single_parameter_sensitivity(...)['single_l1norm'], so it can
be passed to dgsa.visualization.single_pareto (wrap it as {'single_l1norm': result}).

The layout is categorical: code it with one_hot(), one 0/1 column per layout. The quantile L1
of a 0/1 column measures how far the share of that layout in a cluster is from its overall
share, independent of any ordering. Integer codes 1-4 are not usable: the quantile L1 then
depends on the arbitrary order of the codes.
"""
import numpy as np
import pandas as pd

QUANTILE_GRID = np.linspace(0.01, 0.99, 99)


def one_hot(layout, prefix='layout_'):
    """0/1 indicator columns, one per layout value (sorted), as a DataFrame."""
    s = pd.Series(np.asarray(layout))
    return pd.get_dummies(s, prefix=prefix, prefix_sep='').astype(float)


def infer_groups(parameter_values, within_cols):
    """
    Parameter-set id of each row: rows whose set-level columns (all columns not in
    within_cols) are identical belong to the same set. Returns an int array (n_rows,).
    """
    X = np.asarray(parameter_values, float)
    set_cols = [c for c in range(X.shape[1]) if c not in set(within_cols)]
    _, groups = np.unique(X[:, set_cols], axis=0, return_inverse=True)
    return groups.ravel()


def _l1(X, labels, n_clusters, q_prior):
    """(n_params, n_clusters) L1 distance between each cluster's quantiles and the prior's."""
    return np.stack([np.abs(np.quantile(X[labels == c], QUANTILE_GRID, axis=0) - q_prior).sum(axis=0)
                     for c in range(n_clusters)], axis=1)


def block_permutation_sensitivity(parameter_values, clustering, groups, within_cols=(),
                                  alpha=0.95, n_draws=2000, random_seed=None):
    """
    parameter_values : (n_rows, n_params), one row per simulation (rows without a response dropped)
    clustering       : output of dgsa.computation.kmedoids.kmedoids on the same rows
    groups           : (n_rows,) parameter-set id of each row (see infer_groups)
    within_cols      : indices of the columns that vary within a set (the layout indicators)
    alpha            : quantile of the null distances (0.95; 0.91/0.99 for the CI plot)

    Returns a dict: by_cluster (n_params, n_clusters), standardized (n_params,),
    hypothesis_test (standardized >= 1), alpha, sensitivity_method ('l1norm', as the package's
    plots require), null_method, observed (n_params, n_clusters), null_alpha (n_params,
    n_clusters), null (n_draws, n_params, n_clusters).
    """
    X = np.asarray(parameter_values, float)
    labels = np.asarray(clustering['cluster_assignments'])
    groups = np.asarray(groups)
    n, p = X.shape
    if len(labels) != n or len(groups) != n:
        raise ValueError(f"{n} rows, {len(labels)} cluster labels, {len(groups)} group ids")
    if np.isnan(X).any():
        raise ValueError("parameter_values contain NaN")
    n_clusters = len(clustering['medoid_indices'])
    within = np.zeros(p, bool)
    within[list(within_cols)] = True
    set_ids, ginv = np.unique(groups, return_inverse=True)
    ginv = ginv.ravel()
    first = np.array([np.flatnonzero(ginv == g)[0] for g in range(len(set_ids))])
    if not np.allclose(X[:, ~within], X[first][ginv][:, ~within]):
        raise ValueError("set-level columns differ within a group: check groups and within_cols")

    rng = np.random.default_rng(random_seed)
    q_prior = np.quantile(X, QUANTILE_GRID, axis=0)
    observed = _l1(X, labels, n_clusters, q_prior)
    base = np.argsort(ginv, kind='stable')             # rows sorted by set
    wc = np.flatnonzero(within)
    null = np.empty((n_draws, p, n_clusters))
    for d in range(n_draws):
        Xp = X.copy()
        Xp[:, ~within] = X[first[rng.permutation(len(set_ids))]][ginv][:, ~within]   # whole sets
        if wc.size:                                                                 # within each set
            order = np.lexsort((rng.random(n), ginv))                               # sorted by set, random inside
            Xp[np.ix_(base, wc)] = X[np.ix_(order, wc)]
        null[d] = _l1(Xp, labels, n_clusters, q_prior)
    null_alpha = np.quantile(null, alpha, axis=0)
    by_cluster = _ratio(observed, null, null_alpha)
    standardized = by_cluster.mean(axis=1)
    return {'by_cluster': by_cluster, 'standardized': standardized, 'hypothesis_test': standardized >= 1,
            'alpha': alpha, 'sensitivity_method': 'l1norm', 'null_method': 'block permutation',
            'observed': observed, 'null_alpha': null_alpha, 'null': null}


def _ratio(observed, null, null_alpha):
    """
    observed / null_alpha; 0 where the permutation cannot change the distance (no spread in the
    null, e.g. a set-level parameter when every set has the same number of rows in each
    cluster): the design then carries no evidence for that parameter in that cluster.
    """
    fixed = (null.max(axis=0) - null.min(axis=0)) <= 1e-12 * np.maximum(1.0, np.abs(observed))
    with np.errstate(divide='ignore', invalid='ignore'):
        r = observed / null_alpha
    return np.where(fixed, 0.0, r)


def combine_columns(result, parameter_names, combine):
    """
    Replace groups of columns by one score each, e.g. combine={'layout': ['layout_S01', ...]}.
    The observed and the null L1 distances of the group's columns are summed (the null per
    draw, so the columns keep their joint permutation). For one-hot columns the sum is the
    distance between a cluster's layout shares and the overall shares, i.e. one order-free
    layout score. The combined row takes the place of the group's first column.
    Returns (new_result, new_parameter_names).
    """
    names = list(parameter_names)
    rows, new_names = [], []
    members = {c: g for g, cols in combine.items() for c in cols}
    for g, cols in combine.items():
        missing = [c for c in cols if c not in names]
        if missing:
            raise ValueError(f"combine['{g}']: columns not found {missing}")
    for i, c in enumerate(names):
        g = members.get(c)
        if g is None:
            rows.append([i]); new_names.append(c)
        elif c == combine[g][0]:
            rows.append([names.index(m) for m in combine[g]]); new_names.append(g)
    observed = np.stack([result['observed'][r].sum(axis=0) for r in rows])
    null = np.stack([result['null'][:, r].sum(axis=1) for r in rows], axis=1)
    null_alpha = np.quantile(null, result['alpha'], axis=0)
    by_cluster = _ratio(observed, null, null_alpha)
    standardized = by_cluster.mean(axis=1)
    out = dict(result, by_cluster=by_cluster, standardized=standardized, hypothesis_test=standardized >= 1,
               observed=observed, null_alpha=null_alpha, null=null)
    return out, new_names


def sensitivity_at_alphas(result, alphas=(0.91, 0.95, 0.99)):
    """Standardized sensitivity at other alphas from the same null (for single_pareto_ci)."""
    return [_ratio(result['observed'], result['null'], np.quantile(result['null'], a, axis=0)).mean(axis=1)
            for a in alphas]
