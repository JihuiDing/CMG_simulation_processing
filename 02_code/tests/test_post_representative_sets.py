"""Tests for post_representative_sets.py (assembly, clustering, weighted statistics).

Run from the repo root with:  python -m pytest 02_code/tests
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import post_representative_sets as rs  # noqa: E402


def make_inputs(n_params=6):
    pids = np.arange(1, n_params + 1)
    poro = [f'JD_GEOTHERMAL_{100 + p}_PORO.dat' for p in pids]
    cl = pd.concat([pd.DataFrame({'case': pids + (lay - 1) * n_params, 'layout_id': lay,
                                  'INJ1_I': lay, 'INJ1_J': 2, 'PRO1_I': 3, 'PRO1_J': 4,
                                  'param_id': pids, 'KVKH': pids / 10, 'PORO_file': poro})
                    for lay in (1, 2)], ignore_index=True)
    npv = pd.DataFrame({'case': cl['case'], 'npv_usd': cl['case'] * 1e6, 'npv_note': ''})
    npv.loc[npv['case'] == 3, ['npv_usd', 'npv_note']] = [np.nan, 'skipped: not finished']
    dc = pd.DataFrame({'case': cl['case'], 'fault0_max_dCFS_MPa': cl['case'] / 100,
                       'fault1_max_dCFS_MPa': cl['case'] / 10, 'max_dCFS_MPa': cl['case'] / 10,
                       'dcfs_note': ''})
    master = pd.DataFrame({'Parameter': [p.replace('_PORO.dat', '') for p in poro],
                           'Temp_grad': 0.03 + pids / 1000, 'RESULT(string)': 'Complete',
                           'KVKH': pids / 10, 'PORO_file': poro})
    return cl, npv, dc, master


def test_assemble():
    cl, npv, dc, master = make_inputs()
    df = rs.assemble_params_responses(cl, npv, dc, master)
    assert len(df) == 6 and df['param_id'].tolist() == list(range(1, 7))
    assert list(df.columns[:5]) == ['param_id', 'Parameter', 'Temp_grad', 'KVKH', 'PORO_file']
    assert 'RESULT(string)' not in df and 'INJ1_I' not in df and 'layout_id' not in df
    r = df.set_index('param_id')
    assert r.loc[2, 'case_L2'] == 8 and np.isclose(r.loc[2, 'npv_MMusd_L2'], 8)
    assert np.isclose(r.loc[4, 'dCFS_fault1_MPa_L1'], 0.4)
    assert np.isclose(r.loc[4, 'dCFS_max_MPa_L1'], 0.4)
    assert np.isnan(r.loc[3, 'npv_MMusd_L1']) and r.loc[3, 'note_L1'] == 'NPV skipped: not finished'
    assert rs._join_notes([('NPV', 'x'), ('dCFS', 'x'), ('FST', 'y'), ('A', '')]) == 'NPV/dCFS x; FST y'
    assert rs.response_columns(df, [2]) == ['npv_MMusd_L2', 'dCFS_fault0_MPa_L2', 'dCFS_fault1_MPa_L2',
                                            'dCFS_max_MPa_L2']
    assert rs.response_columns(df, [1], rs.OBJECTIVES) == ['npv_MMusd_L1', 'dCFS_max_MPa_L1']
    with pytest.raises(ValueError, match='unknown response group'):
        rs.response_columns(df, [1], ('dCFS',))
    master.loc[0, 'KVKH'] = 9.9
    with pytest.raises(ValueError, match='differ'):
        rs.assemble_params_responses(cl, npv, dc, master)


@pytest.mark.parametrize('method', ['kmedoids', 'kmeans'])
def test_cluster_representatives_well_separated(method):
    # three tight groups of 5, 3 and 2 points: each group is one cluster
    rng = np.random.default_rng(0)
    centres = {1: (0, 0), 2: (10, 0), 3: (0, 10)}
    sizes = {1: 5, 2: 3, 3: 2}
    rows = []
    for g, n in sizes.items():
        for _ in range(n):
            rows.append(centres[g] + rng.normal(scale=0.1, size=2))
    df = pd.DataFrame(rows, columns=['a', 'b'])
    df.insert(0, 'param_id', np.arange(1, len(df) + 1))
    df.loc[len(df)] = [99, np.nan, 0.0]                         # missing value: left out
    reps, labels, dropped = rs.cluster_representatives(df, ['a', 'b'], n_clusters=3, method=method)
    assert dropped == [99]
    assert sorted(reps['n_members']) == [2, 3, 5]
    assert np.isclose(reps['weight'].sum(), 1)
    assert reps['cluster'].tolist() == [1, 2, 3]
    # the representative is a member of its cluster
    for _, r in reps.iterrows():
        assert labels[r['param_id']] == r['cluster']
        assert str(r['param_id']) in r['members'].split(';')
    assert labels.groupby(labels).size().sort_values().tolist() == [2, 3, 5]
    with pytest.raises(ValueError, match='method'):
        rs.cluster_representatives(df, ['a', 'b'], n_clusters=3, method='ward')


def test_kmedoids_matches_brute_force():
    """On a small set, PAM finds the optimal medoids (checked against all combinations)."""
    from itertools import combinations
    X = np.random.default_rng(3).normal(size=(10, 2))
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    best = min(D[:, list(c)].min(axis=1).sum() for c in combinations(range(10), 3))
    med, labels, cost = rs.kmedoids(X, 3, n_init=5, random_state=0)
    assert np.isclose(cost, best)
    assert np.isclose(D[:, med].min(axis=1).sum(), cost)
    assert (labels == np.argmin(D[:, med], axis=1)).all()


def test_weighted_cvar():
    x = np.arange(1.0, 11.0)                                  # 1..10, equal weights
    assert np.isclose(rs.weighted_cvar(x, alpha=0.8), 9.5)    # mean of the top 2
    assert np.isclose(rs.weighted_cvar(x, alpha=0.75), (10 + 9 + 0.5 * 8) / 2.5)   # partial value
    assert np.isclose(rs.weighted_cvar(x, alpha=0.0), x.mean())
    # weights: 10 holds half the weight, so the worst 20 % is all 10
    w = np.r_[np.ones(9), 9.0]
    assert np.isclose(rs.weighted_cvar(x, w, alpha=0.8), 10.0)
    with pytest.raises(ValueError):
        rs.weighted_cvar(x, alpha=1.0)


def test_weighted_stats_and_representativeness():
    x = np.array([1.0, 2.0, 3.0, 10.0])
    assert np.isclose(rs.ensemble_stats(x)['mean'], 4.0)
    assert np.isclose(rs.ensemble_stats(x, [1, 1, 1, 0])['mean'], 2.0)
    assert np.isclose(rs.weighted_quantile(x, 0.5), 2.5)
    # representatives with exact cluster weights reproduce the ensemble mean exactly when the
    # clusters are constant
    df = pd.DataFrame({'param_id': range(1, 7), 'y': [1, 1, 1, 5, 5, 9.0]})
    reps = pd.DataFrame({'param_id': [1, 4, 6], 'weight': [0.5, 2 / 6, 1 / 6]})
    t = rs.representativeness(df, reps, ['y']).set_index('stat')
    assert np.isclose(t.loc['mean', 'reps_weighted'], df['y'].mean())
    assert np.isclose(t.loc['mean', 'err_weighted_per_sd'], 0)
    assert t.loc['mean', 'reps_equal'] == 5.0
    b = rs.random_subset_errors(df, ['y'], n_sets=3, n_draws=50)
    assert set(b['stat']) == set(rs.STATS) and (b['random_abs_err_p90'] >= b['random_abs_err_p50']).all()


def test_assemble_extra_npv_responses_and_text_layouts():
    cl, npv, dc, master = make_inputs()
    cl['layout_id'] = cl['layout_id'].map({1: 'S01', 2: 'S02'})
    npv['net_energy_PJ'] = npv['case'] * 2.0
    npv['water_m3'] = npv['case'] * 1e6
    npv.loc[npv['case'] == 3, ['net_energy_PJ', 'water_m3']] = [5.0, 5e6]   # economics of a skipped case
    df = rs.assemble_params_responses(cl, npv, dc, master, extra_npv_responses=('net_energy_PJ', 'water_m3'))
    r = df.set_index('param_id')
    assert np.isclose(r.loc[2, 'energy_PJ_LS02'], 16.0) and np.isclose(r.loc[2, 'water_Mm3_LS02'], 8.0)
    assert np.isnan(r.loc[3, 'energy_PJ_LS01'])          # no NPV -> no energy response
    assert rs.response_columns(df, ['S01'], ('npv', 'energy')) == ['npv_MMusd_LS01', 'energy_PJ_LS01']
    with pytest.raises(ValueError, match='unknown extra NPV response'):
        rs.assemble_params_responses(cl, npv, dc, master, extra_npv_responses=('npv_usd',))


def test_assemble_with_fst_summary():
    cl, npv, dc, master = make_inputs()
    fst = pd.DataFrame({'case': cl['case'], 'fault0_max_dFST': cl['case'] / 1000, 'fault1_max_dFST': cl['case'] / 100,
                        'fault0_max_FST': 0.3 + cl['case'] / 1000, 'fault1_max_FST': 0.4 + cl['case'] / 1000,
                        'fault0_max_FST_start': 0.3, 'fault1_max_FST_start': 0.4,
                        'fault0_p99_FST': 0.29 + cl['case'] / 1000, 'fault1_p99_FST': 0.39 + cl['case'] / 1000,
                        'max_dFST': cl['case'] / 100, 'max_FST': 0.4 + cl['case'] / 1000, 'fst_note': ''})
    fst.loc[fst['case'] == 8, fst.columns[1:-1]] = np.nan
    fst.loc[fst['case'] == 8, 'fst_note'] = 'not evaluated: OSError'
    df = rs.assemble_params_responses(cl, npv, dc, master, fst_summary=fst)
    r = df.set_index('param_id')
    assert np.isclose(r.loc[4, 'dFST_fault1_L1'], 0.04) and np.isclose(r.loc[4, 'dFST_max_L1'], 0.04)
    assert np.isclose(r.loc[4, 'FST_max_L2'], 0.41)          # case 10
    assert np.isclose(r.loc[4, 'FST_p99_fault1_L2'], 0.40) and np.isclose(r.loc[4, 'FST_p99_fault0_L1'], 0.294)
    assert np.isnan(r.loc[2, 'dFST_max_L2']) and r.loc[2, 'note_L2'] == 'FST not evaluated: OSError'
    assert rs.response_columns(df, [1], ('dFST_max', 'FST_max')) == ['dFST_max_L1', 'FST_max_L1']
    assert rs.response_columns(df, [1], ('dFST_faults',)) == ['dFST_fault0_L1', 'dFST_fault1_L1']
    assert rs.response_columns(df, [1], ('FST_faults',)) == ['FST_fault0_L1', 'FST_fault1_L1']       # not the p99 columns
    assert rs.response_columns(df, [1], ('FST_p99_faults',)) == ['FST_p99_fault0_L1', 'FST_p99_fault1_L1']
    assert not [c for c in df.columns if 'start' in c]                                              # max_FST_start is not a response
    assert 'dFST_max_L1' not in rs.response_columns(df, [1], ('dCFS_faults', 'dCFS_max'))
    # without an FST summary nothing changes
    assert not [c for c in rs.assemble_params_responses(cl, npv, dc, master).columns if 'FST' in c]


def test_assemble_without_dcfs_summary():
    cl, npv, dc, master = make_inputs()
    fst = pd.DataFrame({'case': cl['case'], 'fault0_max_dFST': cl['case'] / 1000, 'fault0_max_FST': 0.4,
                        'max_dFST': cl['case'] / 1000, 'max_FST': 0.4, 'fst_note': ''})
    df = rs.assemble_params_responses(cl, npv, None, master, fst_summary=fst)
    assert not [c for c in df.columns if 'dCFS' in c]
    assert rs.response_columns(df, [1], ('npv', 'dFST_max')) == ['npv_MMusd_L1', 'dFST_max_L1']
    assert df.set_index('param_id').loc[3, 'note_L1'] == 'NPV skipped: not finished'


def test_assemble_with_area_integral_summary():
    cl, npv, dc, master = make_inputs()
    fst = pd.DataFrame({'case': cl['case'], 'fault0_max_dFST': cl['case'] / 1000, 'fault0_max_FST': 0.4,
                        'max_dFST': cl['case'] / 1000, 'max_FST': 0.4, 'fst_note': ''})
    ai = pd.DataFrame({'case': cl['case'], 'dFST_area_integral_km2': cl['case'] / 100,
                       'fault0_dFST_area_integral_km2': cl['case'] / 400, 'fault1_dFST_area_integral_km2': 3 * cl['case'] / 400,
                       'fault0_loaded_area_km2': 1.0, 'dfst_ai_note': ''})
    ai.loc[ai['case'] == 8, ai.columns[1:-1]] = np.nan
    ai.loc[ai['case'] == 8, 'dfst_ai_note'] = 'not evaluated: OSError'
    df = rs.assemble_params_responses(cl, npv, None, master, fst_summary=fst, area_integral_summary=ai)
    r = df.set_index('param_id')
    assert np.isclose(r.loc[4, 'dFST_area_sum_km2_L1'], 0.04) and np.isclose(r.loc[4, 'dFST_area_fault1_km2_L1'], 0.03)
    assert np.isnan(r.loc[2, 'dFST_area_sum_km2_L2']) and r.loc[2, 'note_L2'] == 'FST area not evaluated: OSError'
    assert rs.response_columns(df, [1], ('dFST_area_sum',)) == ['dFST_area_sum_km2_L1']
    assert rs.response_columns(df, [1], ('dFST_area_faults',)) == ['dFST_area_fault0_km2_L1', 'dFST_area_fault1_km2_L1']
    # the dFST groups do not pick up the area columns, and the loaded area is not a response
    assert rs.response_columns(df, [1], ('dFST_faults', 'dFST_max')) == ['dFST_fault0_L1', 'dFST_max_L1']
    assert not [c for c in df.columns if 'loaded' in c]
    # skipped cases: the same note is written once
    assert r.loc[3, 'note_L1'] == 'NPV skipped: not finished'
    with pytest.raises(ValueError, match='area_integral_summary has no'):
        rs.assemble_params_responses(cl, npv, None, master, area_integral_summary=ai[['case', 'dfst_ai_note']])


def test_assemble_ga_case_list():
    """GA case lists: parameter set 'param_set_id' (text), per-case 'case_id', layout ids 'L00001'."""
    cl, npv, dc, master = make_inputs()
    cl['layout_id'] = cl['layout_id'].map({1: 'L00001', 2: 'L00002'})
    cl['param_set_id'] = 'P' + cl.pop('param_id').astype(str).str.zfill(3)
    cl.insert(1, 'case_id', cl['layout_id'] + '_' + cl['param_set_id'])
    df = rs.assemble_params_responses(cl, npv, dc, master, param_col='param_set_id')
    ref = rs.assemble_params_responses(*make_inputs())
    assert df.columns[0] == 'param_set_id' and 'case_id' not in df and 'param_id' not in df
    assert df['param_set_id'].tolist() == [f'P00{p}' for p in range(1, 7)]
    assert df.drop(columns='param_set_id').rename(columns=lambda c: c.replace('_LL0000', '_L')).equals(
        ref.drop(columns='param_id'))
    r = df.set_index('param_set_id')
    assert r.loc['P002', 'case_LL00002'] == 8 and r.loc['P003', 'note_LL00001'] == 'NPV skipped: not finished'
    assert rs.response_columns(df, ['L00001'], rs.OBJECTIVES) == ['npv_MMusd_LL00001', 'dCFS_max_MPa_LL00001']
