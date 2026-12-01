import sys
from pathlib import Path

import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[1] / 'src'))
from dgsa_block_permutation import block_permutation_sensitivity, combine_columns, infer_groups, one_hot, sensitivity_at_alphas  # noqa: E402


def _design(n_sets=60, seed=0):
    rng = np.random.default_rng(seed)
    sets = rng.random((n_sets, 2))                      # 2 set-level parameters
    rows = np.repeat(np.arange(n_sets), 4)
    layout = np.tile(np.arange(4), n_sets)
    X = np.column_stack([sets[rows], one_hot(layout).to_numpy()])
    return X, rows, layout


def _clustering(labels):
    labels = np.asarray(labels)
    k = labels.max() + 1
    return {'cluster_assignments': labels, 'medoid_indices': np.arange(k), 'n_points': np.bincount(labels)}


def test_one_hot_and_infer_groups():
    X, rows, layout = _design()
    assert X.shape == (240, 6) and (X[:, 2:].sum(axis=1) == 1).all()
    g = infer_groups(X, within_cols=[2, 3, 4, 5])
    assert len(np.unique(g)) == 60
    assert all(len(np.unique(rows[g == v])) == 1 for v in np.unique(g))


def test_layout_driven_response():
    X, rows, layout = _design()
    labels = (layout >= 2).astype(int)                   # clusters split by layout only
    r = block_permutation_sensitivity(X, _clustering(labels), rows, within_cols=[2, 3, 4, 5], n_draws=300, random_seed=1)
    assert (r['standardized'][2:] > 2).all()             # every layout indicator sensitive
    assert (r['standardized'][:2] < 1).all()             # set parameters are not


def test_set_driven_response_not_inflated():
    X, rows, layout = _design()
    labels = (X[:, 0] > 0.5).astype(int)                 # clusters set by parameter 0: copies stay together
    r = block_permutation_sensitivity(X, _clustering(labels), rows, within_cols=[2, 3, 4, 5], n_draws=300, random_seed=1)
    assert r['standardized'][0] > 1 and r['standardized'][1] < 1
    assert (r['standardized'][2:] < 1).all()             # every cluster has each layout equally
    lo, mid, hi = sensitivity_at_alphas(r)
    assert np.allclose(mid, r['standardized']) and (lo >= mid).all() and (mid >= hi).all()


def test_combine_layout_columns():
    X, rows, layout = _design()
    names = ['a', 'b', 'layout_S01', 'layout_S02', 'layout_S03', 'layout_S04']
    labels = (layout >= 2).astype(int)
    r = block_permutation_sensitivity(X, _clustering(labels), rows, within_cols=[2, 3, 4, 5], n_draws=300, random_seed=1)
    c, cn = combine_columns(r, names, {'layout': names[2:]})
    assert cn == ['a', 'b', 'layout']
    assert np.allclose(c['standardized'][:2], r['standardized'][:2])
    assert np.allclose(c['observed'][2], r['observed'][2:].sum(axis=0))
    assert c['standardized'][2] > 2 and c['null'].shape == (300, 3, 2)
    lo, mid, hi = sensitivity_at_alphas(c)
    assert np.allclose(mid, c['standardized'])


def test_rejects_wrong_groups():
    X, rows, layout = _design()
    try:
        block_permutation_sensitivity(X, _clustering(layout % 2), np.arange(len(X)) % 7, within_cols=[2, 3, 4, 5], n_draws=5)
    except ValueError as e:
        assert 'differ within a group' in str(e)
    else:
        raise AssertionError('expected ValueError')
