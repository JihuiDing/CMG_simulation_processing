"""Tests for pre_generate_boundary_volmod.py.

Run from the repo root with:  python -m pytest 02_code/tests
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pre_generate_boundary_volmod as bv  # noqa: E402


def model(n_i=8, n_j=7, n_k=6):
    """Active block 2..6 x 1..5 in every layer, with an interior inactive hole at (4, 3)."""
    a = np.zeros((n_i, n_j, n_k), bool)
    a[2:7, 1:6, :] = True
    a[4, 3, :] = False
    return a


def test_outer_ring_excludes_interior_holes_and_other_layers():
    a = model()
    ring = bv.outer_ring(a, k_top=2, k_bot=5)
    layer = ring[:, :, 1]
    expected = np.zeros_like(layer)
    expected[2:7, 1:6] = True
    expected[3:6, 2:5] = False          # interior of the 5 x 5 active patch
    assert np.array_equal(layer, expected)   # the hole at (4, 3) does not create ring blocks
    assert not ring[:, :, 0].any() and not ring[:, :, 5].any()
    assert np.array_equal(ring[:, :, 1], ring[:, :, 4])


def test_ring_touching_grid_edge():
    a = np.ones((4, 3, 1), bool)
    ring = bv.outer_ring(a, 1, 1)
    assert ring[:, :, 0].sum() == 4 * 3 - 2      # all but the 2 interior blocks
    assert not ring[1, 1, 0] and not ring[2, 1, 0]


def test_volmod_include_round_trip(tmp_path):
    a = model()
    ring = bv.outer_ring(a, 2, 5)
    p = bv.write_volmod_include(ring, 1e3, tmp_path, 'test')
    values = []
    for token in p.read_text().split():
        n, v = token.split('*') if '*' in token else (1, token)
        values += [float(v)] * int(n)
    v = np.array(values).reshape(a.shape[2], a.shape[1], a.shape[0]).transpose(2, 1, 0)
    assert np.array_equal(v == 1e3, ring) and np.all(v[~ring] == 1.0)


DAT = """*GRID *CORNER 8 7 6
*PINCHOUTARRAY *ALL
*include '../data_gridfiles/pinch.dat'
*TRANSF 'fault0' 0.2
*AQUIFER  *BOUNDARY
   *AQMETHOD  *SEMI-ANALYTICAL
   *AQGEOM    *RADIAL *INFINITE
   *HFPROP    2.9e6  2.6e5
*END-GRID
*INITIAL
*GEOMECH
*RUN
"""


def test_boundary_dat_text():
    out = bv.boundary_dat_text(DAT, '../data_gridfiles/ring_VOLMOD.dat')
    lines = out.splitlines()
    i_vol = lines.index('*VOLMOD *ALL')
    assert lines[i_vol + 1] == "*include '../data_gridfiles/ring_VOLMOD.dat'"
    assert i_vol > lines.index("*include '../data_gridfiles/pinch.dat'")
    assert lines.index('*NUMERICAL') < lines.index('*GEOMECH')
    assert '*CONVERGE *MAXRES 1.0e-3' in lines
    assert not any(l.strip().upper().startswith(('*AQUIFER', '*AQMETHOD', '*AQGEOM', '*HFPROP')) for l in lines)
    assert "*TRANSF 'fault0' 0.2" in lines
    with pytest.raises(ValueError):
        bv.boundary_dat_text(DAT.replace('*GEOMECH', '*GEOMX'), 'x.dat')
