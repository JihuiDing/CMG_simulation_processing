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
