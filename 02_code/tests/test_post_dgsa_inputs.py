"""Tests for post_dgsa_inputs.py (DGSA parameter/response table)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import post_dgsa_inputs as dg  # noqa: E402
import post_representative_sets as rs  # noqa: E402
from test_post_representative_sets import make_inputs  # noqa: E402


def wide():
    cl, npv, dc, master = make_inputs()
    cl['beta'] = cl['param_id'] * 2.0                     # derived column, must not be a parameter
    return rs.assemble_params_responses(cl, npv, dc, master)


def test_dgsa_table_and_complete_cases():
    df = wide()
    t = dg.dgsa_table(df, parameters=('Temp_grad', 'KVKH'))
    assert list(t.columns) == ['param_id', 'Temp_grad', 'KVKH',
                               'npv_MMusd_L1', 'dCFS_fault0_MPa_L1', 'dCFS_fault1_MPa_L1', 'dCFS_max_MPa_L1',
                               'npv_MMusd_L2', 'dCFS_fault0_MPa_L2', 'dCFS_fault1_MPa_L2', 'dCFS_max_MPa_L2',
                               'note_L1', 'note_L2']
    assert 'beta' not in t and 'PORO_file' not in t and 'case_L1' not in t
    assert t.loc[t['param_id'] == 3, 'note_L1'].item() == 'NPV skipped: not finished'
    assert dg.complete_cases(t, 1) == [1, 2, 4, 5, 6] and dg.complete_cases(t, 2) == list(range(1, 7))
    t2 = dg.dgsa_table(df, parameters=('KVKH',), response_cols=rs.response_columns(df, [2], rs.OBJECTIVES))
    assert list(t2.columns) == ['param_id', 'KVKH', 'npv_MMusd_L2', 'dCFS_max_MPa_L2', 'note_L2']


def test_dgsa_table_rejects_bad_parameters():
    df = wide()
    with pytest.raises(ValueError, match='not in the table'):
        dg.dgsa_table(df, parameters=('Temp_grad', 'nope'))
    with pytest.raises(ValueError, match='derived'):
        dg.dgsa_table(df, parameters=('Temp_grad', 'beta'))
    df['const'] = 1.0
    with pytest.raises(ValueError, match='constant'):
        dg.dgsa_table(df, parameters=('Temp_grad', 'const'))


def test_parameter_correlations():
    rng = np.random.default_rng(0)
    a = rng.uniform(size=200)
    t = pd.DataFrame({'a': a, 'b': a + 0.01 * rng.uniform(size=200), 'c': rng.uniform(size=200)})
    pairs = dg.parameter_correlations(t, parameters=('a', 'b', 'c'), threshold=0.3)
    assert pairs[['parameter_1', 'parameter_2']].values.tolist() == [['a', 'b']]
