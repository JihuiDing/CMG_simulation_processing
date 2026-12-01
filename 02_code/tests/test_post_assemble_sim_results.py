"""Tests for post_assemble_sim_results.py. Run from the repo root: python -m pytest 02_code/tests"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from post_assemble_sim_results import assemble_sim_results, layout_key, missing_results  # noqa: E402


def test_layout_key_format_and_numbering():
    a = pd.Series({'INJ1_I': 66, 'INJ1_J': 110, 'INJ2_I': 69, 'INJ2_J': 92, 'INJ3_I': 73, 'INJ3_J': 80,
                   'PRO1_I': 61, 'PRO1_J': 98, 'PRO2_I': 62, 'PRO2_J': 119, 'PRO3_I': 63, 'PRO3_J': 77})
    assert layout_key(a) == 'I66-110_69-92_73-80|P61-98_62-119_63-77'
    b = pd.Series({'INJ1_I': 73, 'INJ1_J': 80, 'INJ2_I': 66, 'INJ2_J': 110, 'INJ3_I': 69, 'INJ3_J': 92,
                   'PRO1_I': 63, 'PRO1_J': 77, 'PRO2_I': 61, 'PRO2_J': 98, 'PRO3_I': 62, 'PRO3_J': 119})
    assert layout_key(b) == layout_key(a)                       # numbering does not matter
    c = pd.Series({'inj1_i': 5, 'inj1_j': 9, 'inj2_i': 5, 'inj2_j': 3, 'pro1_i': 1, 'pro1_j': 1})
    assert layout_key(c) == 'I5-3_5-9|P1-1'                    # same i: by j; any case of the names
    with pytest.raises(ValueError, match='both _I and _J'):
        layout_key(pd.Series({'INJ1_I': 1, 'PRO1_I': 2, 'PRO1_J': 3}))


def _inputs():
    cl = pd.DataFrame({'case': [3, 1, 2, 4], 'layout_id': ['S01', 'S01', 'S02', 'S02'],
                       'INJ1_I': [10, 10, 30, 30], 'INJ1_J': [11, 11, 31, 31], 'PRO1_I': [20, 20, 40, 40], 'PRO1_J': [21, 21, 41, 41],
                       'param_id': [2, 1, 1, 2], 'PORO_file': ['JD_GEOTHERMAL_8_PORO.dat', 'JD_GEOTHERMAL_7_PORO.dat'] * 2})
    npv = pd.DataFrame({'case': [1, 2, 3, 4], 'npv_usd': [1e6, 2e6, np.nan, 4e6], 'npv_note': ['', '', 'skipped: failed', '']})
    ai = pd.DataFrame({'case': [1, 2, 3, 4], 'dFST_area_integral_km2': [0.1, 0.2, np.nan, 0.4],
                       'fault0_dFST_area_integral_km2': [0.01, 0.02, np.nan, 0.04], 'fault1_dFST_area_integral_km2': [0.09, 0.18, np.nan, 0.36],
                       'dfst_ai_note': ['', '', 'skipped: failed', '']})
    return cl, npv, ai


def test_assemble_columns_order_values():
    cl, npv, ai = _inputs()
    t = assemble_sim_results(cl, npv, ai, results=('dFST_area_fault1_km2', 'npv_MMusd', 'dFST_area_sum_km2'))
    assert list(t.columns) == ['realization', 'layout_key', 'dFST_area_fault1_km2', 'npv_MMusd', 'dFST_area_sum_km2']
    assert t['realization'].tolist() == ['JD_GEOTHERMAL_7', 'JD_GEOTHERMAL_8', 'JD_GEOTHERMAL_8', 'JD_GEOTHERMAL_7']  # case order 1-4
    assert t['layout_key'].tolist() == ['I10-11|P20-21', 'I30-31|P40-41', 'I10-11|P20-21', 'I30-31|P40-41']
    assert np.allclose(t['npv_MMusd'], [1, 2, np.nan, 4], equal_nan=True)
    assert np.allclose(t['dFST_area_fault1_km2'], [0.09, 0.18, np.nan, 0.36], equal_nan=True)
    m = missing_results(t, cl, ['npv_MMusd', 'dFST_area_sum_km2'], notes=((npv, 'npv_note'), (ai, 'dfst_ai_note')))
    assert m['case'].tolist() == [3] and m['note'].item() == 'skipped: failed' and m['empty'].item() == 'npv_MMusd, dFST_area_sum_km2'


def test_assemble_checks():
    cl, npv, ai = _inputs()
    assert list(assemble_sim_results(cl, npv, results=('npv_MMusd',)).columns) == ['realization', 'layout_key', 'npv_MMusd']
    with pytest.raises(ValueError, match='area-integral summary needed'):
        assemble_sim_results(cl, npv, results=('npv_MMusd', 'dFST_area_sum_km2'))
    with pytest.raises(ValueError, match='unknown result'):
        assemble_sim_results(cl, npv, ai, results=('dFST_max',))
    with pytest.raises(ValueError, match='no column fault2'):
        assemble_sim_results(cl, npv, ai, results=('dFST_area_fault2_km2',))


def test_assemble_max_fst():
    cl, npv, ai = _inputs()
    fst = pd.DataFrame({'case': [4, 3, 2, 1], 'max_FST': [0.61, np.nan, 0.45, 0.42],
                        'fault0_max_FST': [0.40, np.nan, 0.38, 0.37], 'fault1_max_FST': [0.61, np.nan, 0.45, 0.42],
                        'fst_note': ['', 'skipped: failed', '', '']})
    t = assemble_sim_results(cl, npv, ai, fst, results=('npv_MMusd', 'max_FST', 'max_FST_fault0'))
    assert list(t.columns) == ['realization', 'layout_key', 'npv_MMusd', 'max_FST', 'max_FST_fault0']
    assert np.allclose(t['max_FST'], [0.42, 0.45, np.nan, 0.61], equal_nan=True)          # case order 1-4
    assert np.allclose(t['max_FST_fault0'], [0.37, 0.38, np.nan, 0.40], equal_nan=True)
    m = missing_results(t, cl, ['max_FST'], notes=((fst, 'fst_note'),))
    assert m['case'].tolist() == [3] and m['note'].item() == 'skipped: failed'
    with pytest.raises(ValueError, match='FST summary'):
        assemble_sim_results(cl, npv, ai, results=('max_FST',))
    ai2 = ai.assign(max_FST=[0.5, 0.6, np.nan, 0.7], fault1_max_FST=[0.5, 0.6, np.nan, 0.7])   # area-integral csv with max_FST
    t2 = assemble_sim_results(cl, npv, ai2, fst, results=('max_FST', 'max_FST_fault1', 'max_FST_fault0'))
    assert np.allclose(t2['max_FST'], [0.5, 0.6, np.nan, 0.7], equal_nan=True)               # taken from the area-integral csv
    assert np.allclose(t2['max_FST_fault1'], [0.5, 0.6, np.nan, 0.7], equal_nan=True)
    assert np.allclose(t2['max_FST_fault0'], [0.37, 0.38, np.nan, 0.40], equal_nan=True)     # not there: FST csv
    assert np.allclose(assemble_sim_results(cl, npv, ai2, results=('max_FST',))['max_FST'], [0.5, 0.6, np.nan, 0.7], equal_nan=True)


def test_assemble_ga_case_id():
    # GA batch: case list with case_id -> first column, in case order; missing_results carries it too
    cl, npv, ai = _inputs()
    cl['case_id'] = ['L1_P2', 'L1_P1', 'L2_P1', 'L2_P2']                                    # cases 3, 1, 2, 4
    t = assemble_sim_results(cl, npv, ai, results=('npv_MMusd',))
    assert list(t.columns) == ['case_id', 'realization', 'layout_key', 'npv_MMusd']
    assert t['case_id'].tolist() == ['L1_P1', 'L2_P1', 'L1_P2', 'L2_P2']
    assert np.allclose(t['npv_MMusd'], [1, 2, np.nan, 4], equal_nan=True)
    m = missing_results(t, cl, ['npv_MMusd'], notes=((npv, 'npv_note'),))
    assert list(m.columns) == ['case', 'case_id', 'realization', 'layout_key', 'empty', 'note']
    assert m['case_id'].tolist() == ['L1_P2']
    assert list(assemble_sim_results(cl, npv, results=('npv_MMusd',), id_col=None).columns)[0] == 'realization'
    with pytest.raises(ValueError, match='duplicated case_id'):
        assemble_sim_results(cl.assign(case_id='L1_P1'), npv, results=('npv_MMusd',))
