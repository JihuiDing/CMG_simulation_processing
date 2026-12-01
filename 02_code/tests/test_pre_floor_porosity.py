"""Tests for pre_floor_porosity.py.

Run from the repo root with:  python -m pytest 02_code/tests
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pre_floor_porosity import floor_active_porosity  # noqa: E402


def test_values_below_floor_are_raised_and_counted():
    phi = np.array([0.0, 5e-9, 9.9e-4, 1e-3, 0.02, 0.25], dtype=np.float32)
    out, n = floor_active_porosity(phi, floor=1e-3)
    assert n == 3
    np.testing.assert_allclose(out, [1e-3, 1e-3, 1e-3, 1e-3, 0.02, 0.25])
    assert out.dtype == np.float64


def test_input_is_not_modified():
    phi = np.array([0.0, 0.1])
    floor_active_porosity(phi, floor=1e-3)
    assert phi[0] == 0.0


def test_no_floor_returns_copy_unchanged():
    phi = np.array([0.0, 0.1])
    for floor in (None, 0):
        out, n = floor_active_porosity(phi, floor=floor)
        assert n == 0
        np.testing.assert_array_equal(out, phi)
        assert out is not phi


def test_negative_floor_rejected():
    with pytest.raises(ValueError):
        floor_active_porosity(np.array([0.1]), floor=-1e-3)
