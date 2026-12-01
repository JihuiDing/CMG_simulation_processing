"""Tests for post_delta_fst.py (fault stress ratio and its change)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import post_delta_fst as fs  # noqa: E402


def test_fault_stress_ratio_known_plane():
    # vertical sigma1 = 30, horizontal 10 (isotropic): plane dipping 45 deg has
    # sigma_n = 20, tau = 10 -> FST = 0.5; a horizontal plane has tau = 0
    S = np.diag([10.0, 10.0, 30.0])[None, None]
    d = np.radians(45)
    n = np.array([[np.sin(d), 0.0, np.cos(d)], [0.0, 0.0, 1.0]])
    fst, sn, tau = fs.fault_stress_ratio(np.repeat(S, 2, axis=0), n)
    assert np.allclose(sn[:, 0], [20, 30]) and np.allclose(tau[:, 0], [10, 0])
    assert np.allclose(fst[:, 0], [0.5, 0.0])
    fst_t, _, _ = fs.fault_stress_ratio(-np.repeat(S, 2, axis=0), n)     # tensile -> NaN
    assert np.isnan(fst_t).all()


def test_weighted_quantile():
    # equal weights: the usual order statistic; unequal: the big cell dominates
    assert fs.weighted_quantile([0.3, 0.1, 0.2, 0.4], [1, 1, 1, 1], 0.5) == 0.2
    assert fs.weighted_quantile([0.3, 0.1, 0.2, 0.4], [1, 1, 1, 1], 1.0) == 0.4
    assert fs.weighted_quantile([0.1, 0.5], [1, 99], 0.99) == 0.5
    assert fs.weighted_quantile([0.5, 0.1], [1, 99], 0.5) == 0.1
    # NaN (tensile cells) left out; all NaN -> NaN
    assert fs.weighted_quantile([np.nan, 0.2, 0.3], [5, 1, 1], 0.99) == 0.3
    assert np.isnan(fs.weighted_quantile([np.nan, np.nan], [1, 1], 0.99))


def test_times_used():
    dates = ['2030-01-01', '2040-01-01', '2050-01-01', '2060-01-01']
    assert fs._times_used(dates, None, None) == (0, [0, 1, 2, 3])
    assert fs._times_used(dates, '2040-01-01', '2050-01-01') == (1, [1, 2])
    with pytest.raises(ValueError, match='not a grid-output date'):
        fs._times_used(dates[:2], None, '2060-01-01')
    with pytest.raises(ValueError, match='not after'):
        fs._times_used(dates, '2040-01-01', '2040-01-01')


def test_summarize_and_read_existing(tmp_path):
    row = {'start_date': '2030-01-01', 'end_date_used': '2060-01-01', 'k_range': '',
           'fault0_max_dFST': 0.01, 'fault0_max_FST': 0.4, 'max_dFST': 0.01, 'max_FST': 0.4}
    s = fs.summarize_fst({1: row}, [1, 2, 3], skip_cases={2: 'bad run'}, errors={3: 'OSError: x'})
    assert s['case'].tolist() == [1, 2, 3] and list(s.columns[:3]) == ['case', 'max_dFST', 'max_FST']
    assert s['fst_note'].tolist() == ['', 'skipped: bad run', 'not evaluated: OSError: x']
    p = tmp_path / 's.csv'
    s.to_csv(p, index=False)
    kept = fs.read_existing(p, end_date_wanted='2060-01-01')
    assert list(kept) == [1] and kept[1]['fault0_max_dFST'] == 0.01
    assert fs.read_existing(p, k_range=(5, 20)) == {}
    assert fs.read_existing(p, start_date_wanted='2040-01-01') == {}
    assert fs.read_existing(tmp_path / 'missing.csv') == {}


def test_dfst_area_integral():
    # 4 cells: fault 0 (cells 0-2), fault 1 (cell 3); times: start, t1, t2
    fst = np.array([[0.30, 0.35, 0.40],      # +0.05, +0.10
                    [0.30, 0.30005, 0.20],   # below the noise floor, then a decrease
                    [0.30, np.nan, 0.50],    # tensile at t1 (counts 0), +0.20 at t2
                    [0.40, 0.41, 0.42]])     # fault 1: +0.01, +0.02
    area = np.array([1e6, 2e6, 0.5e6, 3e6])
    out = fs.dfst_area_integral(fst, area, np.array([0, 0, 0, 1]), [0, 1, 2], noise_floor=1e-4)
    f0, f1 = out[0], out[1]
    assert np.allclose(f0['I_km2'], [0.05 * 1, 0.10 * 1 + 0.20 * 0.5])
    assert np.allclose(f0['loaded_km2'], [1.0, 1.5])
    assert np.allclose(f0['max_FST_loaded'], [0.35, 0.50])
    assert f0['fault_area_km2'] == 3.5 and f0['n_cells'] == 3 and f0['n_tensile_cells'] == 1
    assert np.allclose(f1['I_km2'], [0.03, 0.06])
    # largest ratio of any cell at any time, start included (not only loaded cells)
    assert f0['max_FST'] == 0.50 and f0['max_FST_cell'] == 2 and f0['max_FST_time'] == 2 and f0['max_FST_start'] == 0.30
    assert f1['max_FST'] == 0.42 and f1['max_FST_cell'] == 3 and f1['max_FST_time'] == 2
    start_max = fs.dfst_area_integral(np.array([[0.55, 0.50], [0.30, 0.31]]), np.ones(2), np.zeros(2), [0, 1])[0]
    assert start_max['max_FST'] == 0.55 and start_max['max_FST_time'] == 0 and np.allclose(start_max['max_FST_loaded'], [0.31])
    # unchanged: no loading; a missing area raises
    flat = fs.dfst_area_integral(np.full((2, 2), 0.3), np.ones(2), np.zeros(2), [0, 1])[0]
    assert flat['I_km2'][0] == 0 and flat['loaded_km2'][0] == 0 and np.isnan(flat['max_FST_loaded'][0])
    with pytest.raises(ValueError, match="positive area"):
        fs.dfst_area_integral(fst, np.array([1.0, np.nan, 1.0, 1.0]), np.zeros(4), [0, 1])


def test_area_integral_summary_and_resume(tmp_path):
    row = {'start_date': '2030-01-01', 'end_date_used': '2060-01-01', 'k_range': '2-22', 'noise_floor': 1e-4,
           'fault0_dFST_area_integral_km2': 0.01, 'dFST_area_integral_km2': 0.012, 'area_integral_date': '2060-01-01',
           'fault0_max_FST': 0.45, 'max_FST': 0.45}
    s = fs.summarize_area_integral({1: row}, [1, 2, 3], skip_cases={2: 'bad run'}, errors={3: 'OSError: x'})
    assert list(s.columns[:4]) == ['case', 'dFST_area_integral_km2', 'area_integral_date', 'max_FST']
    assert s['dfst_ai_note'].tolist() == ['', 'skipped: bad run', 'not evaluated: OSError: x']
    p = tmp_path / 'ai.csv'
    s.to_csv(p, index=False)
    assert list(fs.read_existing_area_integral(p, k_range=(2, 22))) == [1]
    assert fs.read_existing_area_integral(p, k_range=None) == {}                 # other layers: recompute
    assert fs.read_existing_area_integral(p, k_range=(2, 22), noise_floor=1e-3) == {}
    assert fs.read_existing_area_integral(p, k_range=(2, 22))[1]['max_FST'] == 0.45
    s.drop(columns=['max_FST', 'fault0_max_FST']).to_csv(p, index=False)       # csv from before max_FST: recompute
    assert fs.read_existing_area_integral(p, k_range=(2, 22)) == {}
