"""
Representative parameter sets from the simulated ensemble, by clustering on the responses.

Purpose: choose n (e.g. 20) of the sampled parameter sets to run the well-placement
optimization on, so that the optimization is cheaper while its objectives still approximate
those of the whole ensemble (on which the optimized layouts are validated afterwards).

1. `assemble_params_responses`: one row per parameter set, with every sampled parameter
   (Petrel ensemble + CMG Latin hypercube, from the sampled-parameter master) followed by the
   responses of each layout: NPV (MM$), the maximum delta CFS of every fault and the maximum
   over the faults (MPa).
2. `cluster_representatives`: clustering on the standardized responses (z-scores of the chosen
   columns, optional log10 and column weights). Default `method='kmedoids'` (PAM): the
   representatives are the medoids, actual parameter sets. `method='kmeans'`: the member
   closest to each cluster mean. Weight = cluster size / number of sets.
3. `representativeness` and `random_subset_errors`: ensemble statistics (mean, std, P10, P50,
   P90) of every response from the representatives (weighted and unweighted) against the whole
   ensemble, and the same errors for random subsets of the same size as a baseline.

Default choice (human, 2026-10-14; 03_results/2026-10-14_representative_sets/): k-medoids on
the optimization objectives (NPV and max-over-faults delta CFS of each layout), no log. An
objective over the representatives (e.g. for NSGA-II) must be aggregated with the weights:
a weighted mean, P90 or CVaR approximates the ensemble one; the maximum over the
representatives (worst case) does not.

Column names: responses are `npv_MMusd_L<layout>`, `dCFS_fault<f>_MPa_L<layout>`,
`dCFS_max_MPa_L<layout>`.
"""

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from threadpoolctl import threadpool_limits

STATS = ('mean', 'std', 'p10', 'p50', 'p90')
METHODS = ('kmedoids', 'kmeans')
# response groups -> column prefixes (see response_columns)
RESPONSE_GROUPS = {'npv': 'npv_MMusd_', 'dCFS_max': 'dCFS_max_MPa_', 'dCFS_faults': 'dCFS_fault',
                   'energy': 'energy_PJ_', 'water': 'water_Mm3_',
                   # fault stress ratio (post3-6, optional): change and absolute maximum
                   'dFST_max': 'dFST_max_', 'dFST_faults': 'dFST_fault', 'FST_max': 'FST_max_', 'FST_faults': 'FST_fault',
                   'FST_p99_faults': 'FST_p99_fault',
                   # area-integrated dFST (post3_dFST_area_integral_from_sr3, optional), km2
                   'dFST_area_sum': 'dFST_area_sum_', 'dFST_area_faults': 'dFST_area_fault'}
# optional NPV-summary columns -> (response prefix, factor); see assemble_params_responses(extra_npv_responses=...)
EXTRA_NPV_RESPONSES = {'net_energy_PJ': ('energy_PJ_', 1.0), 'water_m3': ('water_Mm3_', 1e-6)}
OBJECTIVES = ('npv', 'dCFS_max')
# master columns that are not parameters (Petrel run status)
NON_PARAMETER_COLUMNS = ('RESULT(string)',)


# ------------------------------------------------------------------- assemble --

def assemble_params_responses(case_list, npv_summary, dcfs_summary, master=None,
                              case_col='case', layout_col='layout_id', param_col='param_id',
                              extra_npv_responses=(), fst_summary=None, area_integral_summary=None):
    """
    One row per parameter set: `param_id`, the sampled parameters, then per layout the case
    number, NPV and the maximum delta CFS of each fault, and a note for missing responses.

    case_list    : case definitions (case, layout_id, well cells, param_id, CMG parameters,
                   property file names); GA case lists name the set `param_set_id` (pass
                   param_col='param_set_id') and have a per-case `case_id`, dropped like case
    npv_summary  : output of post2_calculate_npv.ipynb (case, npv_usd, npv_note)
    dcfs_summary : output of post3_delta_CFS_from_sr3.ipynb (case, fault<f>_max_dCFS_MPa,
                   dcfs_note); None leaves out the dCFS responses (e.g. when only dFST was computed)
    master       : sampled-parameter master (Petrel + CMG parameters, one row per
                   realization). Joined on PORO_file; its columns shared with the case list
                   must be identical (raises otherwise). None uses the case-list parameters only.
    extra_npv_responses : NPV-summary columns added as responses after the NPV, from
                   EXTRA_NPV_RESPONSES: 'net_energy_PJ' -> energy_PJ_L<layout> (net thermal
                   energy over the NPV horizon), 'water_m3' -> water_Mm3_L<layout> (water volume
                   charged for handling). Default none (as for the representative sets).
    fst_summary  : optional output of post3_delta_FST_from_sr3.ipynb (case, fault<f>_max_dFST,
                   fault<f>_max_FST, fst_note); adds dFST_fault<f>_L<layout>, dFST_max_L<layout>
                   (largest increase of the fault stress ratio) and FST_fault<f>_L<layout>,
                   FST_max_L<layout> (largest ratio, for the FST <= 0.6 constraint), and, if the
                   summary has fault<f>_p99_FST, FST_p99_fault<f>_L<layout> (area-weighted 99th
                   percentile of the ratio). Dimensionless.
    area_integral_summary : optional output of post3_dFST_area_integral_from_sr3.ipynb (case,
                   fault<f>_dFST_area_integral_km2, dFST_area_integral_km2, dfst_ai_note); adds
                   dFST_area_fault<f>_km2_L<layout> and dFST_area_sum_km2_L<layout> (sum over the
                   faults), km2.
    """
    unknown = set(extra_npv_responses) - set(EXTRA_NPV_RESPONSES)
    if unknown:
        raise ValueError(f"unknown extra NPV response(s) {sorted(unknown)}; use {list(EXTRA_NPV_RESPONSES)}")
    params = (case_list.drop_duplicates(param_col).sort_values(param_col)
              .drop(columns=[case_col, layout_col] + [c for c in case_list.columns
                                                      if c == 'case_id' or (c[:3] in ('INJ', 'PRO') and c[-2:] in ('_I', '_J'))]))
    if case_list.groupby(param_col)['PORO_file'].nunique().max() > 1:
        raise ValueError(f"a {param_col} has more than one realization in the case list")
    if master is not None:
        master = master.drop(columns=[c for c in NON_PARAMETER_COLUMNS if c in master.columns])
        shared = [c for c in master.columns if c in params.columns and c != 'PORO_file']
        j = params[['PORO_file'] + shared].merge(master, on='PORO_file', how='left',
                                                 suffixes=('', '_master'), indicator=True)
        if (j['_merge'] != 'both').any():
            raise ValueError(f"realizations missing in the master: {j.loc[j['_merge'] != 'both', 'PORO_file'].tolist()}")
        diff = [c for c in shared if not (j[c].astype(str) == j[f'{c}_master'].astype(str)).all()]
        if diff:
            raise ValueError(f"case list and master differ in {diff}")
        extra = [c for c in master.columns if c not in params.columns]
        params = params.merge(master[['PORO_file'] + extra], on='PORO_file', how='left')
        # Petrel columns first (as in the master), then the CMG ones
        order = [param_col] + [c for c in master.columns if c in params.columns] + \
                [c for c in params.columns if c not in master.columns and c != param_col]
        params = params[order]

    fault_cols = [] if dcfs_summary is None else [
        c for c in dcfs_summary.columns if c.startswith('fault') and c.endswith('_max_dCFS_MPa')]
    resp = (case_list[[case_col, layout_col, param_col]]
            .merge(npv_summary[[case_col, 'npv_usd', 'npv_note'] + list(extra_npv_responses)], on=case_col, how='left'))
    if dcfs_summary is not None:
        resp = resp.merge(dcfs_summary[[case_col] + fault_cols + ['dcfs_note']], on=case_col, how='left')
    else:
        resp['dcfs_note'] = ''
    fst_d, fst_a, fst_p = [], [], []
    if fst_summary is not None:
        fst_d = [c for c in fst_summary.columns if c.startswith('fault') and c.endswith('_max_dFST')]
        fst_a = [c for c in fst_summary.columns if c.startswith('fault') and c.endswith('_max_FST')]
        fst_p = [c for c in fst_summary.columns if c.startswith('fault') and c.endswith('_p99_FST')]
        if not fst_d:
            raise ValueError('fst_summary has no fault<f>_max_dFST columns')
        fst = fst_summary[[case_col] + fst_d + fst_a + fst_p + ['fst_note']].rename(columns={'fst_note': '_fst_note'})
        resp = resp.merge(fst, on=case_col, how='left')
    else:
        resp['_fst_note'] = ''
    ai_f = []
    if area_integral_summary is not None:
        ai_f = [c for c in area_integral_summary.columns if c.startswith('fault') and c.endswith('_dFST_area_integral_km2')]
        if not ai_f or 'dFST_area_integral_km2' not in area_integral_summary:
            raise ValueError('area_integral_summary has no fault<f>_dFST_area_integral_km2 / dFST_area_integral_km2 columns')
        ai = area_integral_summary[[case_col] + ai_f + ['dFST_area_integral_km2', 'dfst_ai_note']].rename(
            columns={'dFST_area_integral_km2': '_ai_sum', 'dfst_ai_note': '_ai_note'})
        resp = resp.merge(ai, on=case_col, how='left')
    else:
        resp['_ai_note'] = ''
    out = params.reset_index(drop=True)
    for lay in sorted(resp[layout_col].unique()):
        r = resp[resp[layout_col] == lay].set_index(param_col)
        block = pd.DataFrame({f'case_L{lay}': r[case_col],
                              f'npv_MMusd_L{lay}': r['npv_usd'] / 1e6})
        for c in extra_npv_responses:
            prefix, factor = EXTRA_NPV_RESPONSES[c]
            # only where the case has an NPV (the summary keeps the economics of skipped cases empty)
            block[f'{prefix}L{lay}'] = (r[c] * factor).where(r['npv_usd'].notna())
        for c in fault_cols:
            block[f"dCFS_{c.split('_')[0]}_MPa_L{lay}"] = r[c]
        if fault_cols:
            block[f'dCFS_max_MPa_L{lay}'] = r[fault_cols].max(axis=1, skipna=False)
        for cols, kind in ((fst_d, 'dFST'), (fst_a, 'FST')):
            for c in cols:
                block[f"{kind}_{c.split('_')[0]}_L{lay}"] = r[c]
            if cols:
                block[f'{kind}_max_L{lay}'] = r[cols].max(axis=1, skipna=False)
        for c in fst_p:
            block[f"FST_p99_{c.split('_')[0]}_L{lay}"] = r[c]
        for c in ai_f:
            block[f"dFST_area_{c.split('_')[0]}_km2_L{lay}"] = r[c]
        if ai_f:
            block[f'dFST_area_sum_km2_L{lay}'] = r['_ai_sum']
        block[f'note_L{lay}'] = [_join_notes((('NPV', n), ('dCFS', d), ('FST', fn), ('FST area', an)))
                                 for n, d, fn, an in zip(r['npv_note'], r['dcfs_note'], r['_fst_note'], r['_ai_note'])]
        out = out.merge(block, left_on=param_col, right_index=True, how='left')
    return out


def _join_notes(pairs):
    """'NPV x; dCFS y' from (kind, note) pairs; the same note of several kinds is written once ('NPV/dCFS x')."""
    pairs = [(k, n) for k, n in pairs if isinstance(n, str) and n]
    out = {}
    for k, n in pairs:
        out.setdefault(n, []).append(k)
    return '; '.join(f"{'/'.join(kinds)} {n}" for n, kinds in out.items())


def response_columns(df, layouts=None, responses=tuple(RESPONSE_GROUPS)):
    """
    Response columns of `assemble_params_responses` for the given layouts (None = all).
    responses: groups of RESPONSE_GROUPS, 'npv', 'dCFS_max' (max over the faults),
    'dCFS_faults' (each fault), 'energy', 'water' (if assembled); OBJECTIVES = ('npv', 'dCFS_max').
    """
    unknown = set(responses) - set(RESPONSE_GROUPS)
    if unknown:
        raise ValueError(f"unknown response group(s) {sorted(unknown)}; use {list(RESPONSE_GROUPS)}")
    cols = [c for c in df.columns if c.startswith(tuple(RESPONSE_GROUPS[r] for r in responses))]
    if layouts is not None:
        # layout ids may be numbers (1, 2) or text ('S01'); compare as text
        cols = [c for c in cols if c.rsplit('_L', 1)[1] in {str(l) for l in layouts}]
    return cols


# -------------------------------------------------------------------- cluster --

def scaled_features(df, columns, log_columns=(), column_weights=None):
    """
    z-scores of `columns` (log10 first for `log_columns`), each multiplied by its weight
    (default 1). Returns an (n_rows, n_columns) array.
    """
    X = df[list(columns)].to_numpy(dtype=float).copy()
    for n, c in enumerate(columns):
        if c in log_columns:
            if (X[:, n] <= 0).any():
                raise ValueError(f"log of non-positive values in {c}")
            X[:, n] = np.log10(X[:, n])
    sd = X.std(axis=0)
    if (sd == 0).any():
        raise ValueError(f"constant column(s): {[c for c, s in zip(columns, sd) if s == 0]}")
    X = (X - X.mean(axis=0)) / sd
    w = np.array([1.0 if column_weights is None else column_weights.get(c, 1.0) for c in columns])
    # rounded so that a csv round trip (differences ~1e-14) cannot change the k-means result:
    # the k-means objective here has many near-equal local minima, and a 3e-14 difference in
    # the input did select a different solution
    return np.round(X * w, 10)


def kmedoids(X, n_clusters, n_init=20, random_state=11):
    """
    k-medoids (PAM) on the rows of X with Euclidean distances: from `n_init` starts (the
    first greedy BUILD, the others random), best-improvement swaps of a medoid with a
    non-medoid until no swap lowers the total distance of the rows to their nearest medoid.
    Returns (medoid row indices, labels, total cost) of the lowest-cost solution.
    """
    n = len(X)
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=-1)
    rng = np.random.default_rng(random_state)
    best = None
    for start in range(n_init):
        if start == 0:      # BUILD: greedily add the medoid that lowers the cost most
            med = [int(np.argmin(D.sum(axis=0)))]
            while len(med) < n_clusters:
                near = D[:, med].min(axis=1)
                gain = np.maximum(near[:, None] - D, 0).sum(axis=0)
                gain[med] = -1
                med.append(int(np.argmax(gain)))
        else:
            med = [int(v) for v in rng.choice(n, n_clusters, replace=False)]
        cost = D[:, med].min(axis=1).sum()
        while True:
            best_swap = (0.0, None, None)
            for i in range(n_clusters):
                others = [m for j, m in enumerate(med) if j != i]
                near_other = D[:, others].min(axis=1)
                trial = np.minimum(near_other[:, None], D).sum(axis=0)   # cost if medoid i -> h
                trial[med] = np.inf
                h = int(np.argmin(trial))
                if trial[h] - cost < best_swap[0] - 1e-12:
                    best_swap = (trial[h] - cost, i, h)
            if best_swap[1] is None:
                break
            med[best_swap[1]] = best_swap[2]
            cost += best_swap[0]
        if best is None or cost < best[2] - 1e-12:
            best = (list(med), np.argmin(D[:, med], axis=1), cost)
    return np.array(best[0]), best[1], best[2]


def cluster_representatives(df, columns, n_clusters=20, method='kmedoids', random_state=11,
                            n_init=None, log_columns=(), column_weights=None, id_col='param_id'):
    """
    Cluster the rows of `df` on the scaled `columns` (rows with a missing value in any of them
    are left out and reported) and pick one representative per cluster; its weight is the
    cluster size / number of rows.

    method : 'kmedoids' (default; representative = medoid) or 'kmeans' (representative =
             member closest to the cluster mean)
    n_init : starts (default 20 for k-medoids, 100 for k-means); the best solution is kept

    Returns (reps, labels, dropped):
      reps    : one row per cluster, sorted by representative id: cluster, id, n_members,
                weight, distance_to_centre (of the representative to its cluster mean, in the
                scaled space), members (';'-separated ids), then `columns`
      labels  : Series id -> cluster for the rows used
      dropped : ids left out because of missing values
    """
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}, got {method!r}")
    ok = df[list(columns)].notna().all(axis=1)
    dropped = df.loc[~ok, id_col].tolist()
    d = df[ok].reset_index(drop=True)
    if len(d) < n_clusters:
        raise ValueError(f"{len(d)} rows for {n_clusters} clusters")
    X = scaled_features(d, columns, log_columns, column_weights)
    if method == 'kmedoids':
        medoids, labels_raw, _ = kmedoids(X, n_clusters, n_init=n_init or 20, random_state=random_state)
    else:
        # one thread: same result, and on Windows/MKL about 400x faster for this small problem
        # (sklearn warns of a memory leak with more threads than data chunks)
        with threadpool_limits(1):
            km = KMeans(n_clusters=n_clusters, n_init=n_init or 100, random_state=random_state).fit(X)
        labels_raw = km.labels_
    rows = []
    for k in range(n_clusters):
        m = np.flatnonzero(labels_raw == k)
        dist = np.linalg.norm(X[m] - X[m].mean(axis=0), axis=1)
        best = medoids[k] if method == 'kmedoids' else m[np.argmin(dist)]
        rows.append({'cluster_raw': k, id_col: d.loc[best, id_col], 'n_members': len(m),
                     'weight': len(m) / len(d),
                     'distance_to_centre': float(np.linalg.norm(X[best] - X[m].mean(axis=0))),
                     'members': ';'.join(str(v) for v in sorted(d.loc[m, id_col]))})
    # clusters numbered by the representative's id, so labels are reproducible
    reps = pd.DataFrame(rows).sort_values(id_col).reset_index(drop=True)
    reps.insert(0, 'cluster', np.arange(1, n_clusters + 1))
    relabel = dict(zip(reps['cluster_raw'], reps['cluster']))
    labels = pd.Series([relabel[k] for k in labels_raw], index=d[id_col], name='cluster')
    reps = reps.drop(columns='cluster_raw').merge(d[[id_col] + list(columns)], on=id_col)
    return reps, labels, dropped


# ---------------------------------------------------------- representativeness --

def weighted_quantile(x, q, w=None):
    """Quantile q (0-1) of x with weights w (None = equal); linear in the weighted CDF midpoints."""
    x = np.asarray(x, float)
    w = np.ones_like(x) if w is None else np.asarray(w, float)
    o = np.argsort(x)
    x, w = x[o], w[o]
    cdf = (np.cumsum(w) - 0.5 * w) / w.sum()
    return float(np.interp(q, cdf, x))


def weighted_cvar(x, w=None, alpha=0.8):
    """
    Conditional value at risk: weighted mean of the highest values of x that together hold
    (1 - alpha) of the weight (the last value counted partly). alpha = 0.8: mean of the worst
    20 %. Suggested aggregate of delta CFS over the representatives (03_results/
    2026-10-14_representative_sets/: CVaR80 is estimated about as well as the mean by 20
    weighted representatives, P90 is not).
    """
    if not 0 <= alpha < 1:
        raise ValueError(f"alpha must be in [0, 1), got {alpha}")
    x = np.asarray(x, float)
    w = np.ones_like(x) if w is None else np.asarray(w, float)
    o = np.argsort(x)[::-1]
    x, w = x[o], w[o] / w.sum()
    tail = 1.0 - alpha
    take = np.clip(tail - (np.cumsum(w) - w), 0.0, w)   # weight of each value inside the tail
    return float(np.sum(x * take) / tail)


def ensemble_stats(x, w=None):
    """mean, std, P10, P50, P90 of x (weights w; None = equal)."""
    x = np.asarray(x, float)
    w = np.ones_like(x) if w is None else np.asarray(w, float)
    mean = np.average(x, weights=w)
    return {'mean': mean, 'std': float(np.sqrt(np.average((x - mean) ** 2, weights=w))),
            'p10': weighted_quantile(x, 0.1, w), 'p50': weighted_quantile(x, 0.5, w),
            'p90': weighted_quantile(x, 0.9, w)}


def representativeness(df, reps, columns, id_col='param_id'):
    """
    Long table: per response column and statistic, the ensemble value (all rows with a value),
    the value from the representatives with their weights and with equal weights, and the
    errors relative to the ensemble standard deviation of that column.
    """
    sub = reps[[id_col, 'weight']].merge(df[[id_col] + list(columns)], on=id_col)
    rows = []
    for c in columns:
        full = df[c].dropna().to_numpy()
        ens = ensemble_stats(full)
        rw = ensemble_stats(sub[c], sub['weight'])
        re = ensemble_stats(sub[c])
        for s in STATS:
            rows.append({'column': c, 'stat': s, 'ensemble': ens[s], 'reps_weighted': rw[s],
                         'reps_equal': re[s],
                         'err_weighted_per_sd': (rw[s] - ens[s]) / ens['std'],
                         'err_equal_per_sd': (re[s] - ens[s]) / ens['std']})
    return pd.DataFrame(rows)


def random_subset_errors(df, columns, n_sets=20, n_draws=1000, random_state=0):
    """
    Baseline: |error| / ensemble std of each statistic for `n_draws` random subsets of
    `n_sets` rows (equal weights). Returns a long table: column, stat, p50 and p90 of the
    absolute error over the draws.
    """
    rng = np.random.default_rng(random_state)
    d = df[list(columns)].dropna()
    ens = {c: ensemble_stats(d[c]) for c in columns}
    err = {(c, s): [] for c in columns for s in STATS}
    for _ in range(n_draws):
        idx = rng.choice(len(d), n_sets, replace=False)
        for c in columns:
            st = ensemble_stats(d[c].to_numpy()[idx])
            for s in STATS:
                err[(c, s)].append(abs(st[s] - ens[c][s]) / ens[c]['std'])
    return pd.DataFrame([{'column': c, 'stat': s, 'random_abs_err_p50': np.median(v),
                          'random_abs_err_p90': np.percentile(v, 90)} for (c, s), v in err.items()])
