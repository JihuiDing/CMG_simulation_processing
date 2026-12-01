"""Tests for post_extract_fault_id_and_assemble.py (fault-plane area column).

Run from the repo root with:  python -m pytest 02_code/tests
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import post_extract_fault_id_and_assemble as fa  # noqa: E402


PETREL_HEADER = """Petrel Fault Property Exporter.  Values written as SI values.
Undefined value:\t-9999
Cell origin:\t(I=0, J=max, K)
Exported by : Petrel
Grid :    test
12
Fault Name
X
Y
Z
I1
J1
K1
I2
J2
K2
Dip\tRotation\tDip angle
Dip direction\tRotation\tDip azimuth
"""


def faces_table(rows):
    import pandas as pd
    return pd.DataFrame(rows, columns=['fault', 'X', 'Y', 'Z', 'I1', 'J1', 'K1', 'I2', 'J2', 'K2', 'dip', 'dip_azimuth'])


def test_read_petrel_fault_properties(tmp_path):
    p = tmp_path / 'f.txt'
    p.write_text(PETREL_HEADER + "fault0\t1.5\t2.5\t-100\t2\t3\t1\t-9999\t-9999\t-9999\t0.5\t1.0\n")
    df = fa.read_petrel_fault_properties(p)
    assert df.iloc[0].tolist() == ['fault0', 1.5, 2.5, -100, 2, 3, 1, -9999, -9999, -9999, 0.5, 1.0]
    p.write_text(PETREL_HEADER.replace('Dip direction', 'Strike') + "fault0\t1\t2\t3\t1\t1\t1\t1\t1\t1\t0\t0\n")
    with pytest.raises(ValueError, match="unexpected columns"):
        fa.read_petrel_fault_properties(p)


def test_add_fault_dip():
    ni, nj, nk = 3, 4, 2
    coor = np.full((ni, nj, nk, 4), np.nan)
    i, j, k = np.indices((ni, nj, nk))
    coor[..., 0], coor[..., 1], coor[..., 2] = i * 10.0, j * 10.0, 100.0 + k * 10.0
    coor[0, 3, 0, 3] = 0             # Petrel (1, 1, 1) -> CMG (0, nj - 1, 0)
    coor[1, 2, 1, 3] = 0             # no record: nearest face point of fault 0
    coor[2, 0, 0, 3] = 1             # Petrel (3, 4, 1), both sides
    d = np.radians
    faces = faces_table([
        ['f0', 0.0, 30.0, -100.0, 1, 1, 1, -9999, -9999, -9999, d(30), d(359)],
        ['f0', 0.0, 30.0, -100.0, 1, 1, 1, -9999, -9999, -9999, d(40), d(1)],
        ['f0', 10.0, 20.0, -111.0, -9999, -9999, -9999, -9999, -9999, -9999, d(50), d(90)],   # point only; nearest to cell (1, 2, 1)
        ['f3', 20.0, 0.0, -100.0, 3, 4, 1, 3, 4, 1, d(60), d(120)],
    ])
    out, counts = fa.add_fault_dip(coor, faces, {'f0': 0, 'f3': 1})
    assert out.shape == (ni, nj, nk, 6)
    assert np.allclose(out[0, 3, 0, 4:], [35.0, 0.0], atol=1e-9) or np.allclose(out[0, 3, 0, 4:], [35.0, 360.0])
    assert np.allclose(out[2, 0, 0, 4:], [60.0, 120.0])
    assert np.allclose(out[1, 2, 1, 4:], [50.0, 90.0])
    assert np.isnan(out[..., 4]).sum() == ni * nj * nk - 3
    assert counts == {'from_records': 2, 'filled_fault0': 1, 'filled_fault1': 0}
    with pytest.raises(ValueError, match="without a fault id"):
        fa.add_fault_dip(coor, faces, {'f0': 0})
    bad = faces.copy()
    bad.loc[0, 'J1'] = 2             # a non-fault cell
    with pytest.raises(ValueError, match="not cells of their fault"):
        fa.add_fault_dip(coor, bad, {'f0': 0, 'f3': 1})


def test_add_fault_area():
    coor = np.full((4, 3, 2, 6), np.nan)
    coor[..., :3] = 1.0
    coor[2, 1, 0, 3:] = [1, 90.0, 90.0]            # vertical plane x = const
    coor[0, 2, 1, 3:] = [0, 0.0, 0.0]              # horizontal plane
    bs = np.zeros((4, 3, 2, 3))
    bs[...] = [50.0, 40.0, 10.0]
    bs[0, 2, 1] = [20.0, 30.0, 5.0]
    out = fa.add_fault_area(coor, bs)
    assert out.shape == (4, 3, 2, 7)
    assert np.array_equal(out[..., :6], coor, equal_nan=True)
    assert np.isclose(out[2, 1, 0, 6], 40 * 10) and np.isclose(out[0, 2, 1, 6], 20 * 30)
    assert np.isnan(out[..., 6]).sum() == 4 * 3 * 2 - 2


def test_add_fault_area_checks():
    coor = np.full((2, 2, 2, 6), np.nan)
    coor[0, 0, 0, 3] = 0                           # fault cell without dip
    with pytest.raises(ValueError, match="without dip"):
        fa.add_fault_area(coor, np.ones((2, 2, 2, 3)))
    with pytest.raises(ValueError, match="does not match"):
        fa.add_fault_area(np.full((2, 2, 2, 6), np.nan), np.ones((2, 2, 3, 3)))


def test_read_block_size_order(tmp_path):
    h5py = pytest.importorskip("h5py")
    ni, nj, nk = 3, 2, 2
    flat = np.zeros((nk, nj, ni, 3))
    for k in range(nk):
        for j in range(nj):
            for i in range(ni):
                flat[k, j, i] = [i, 10 * j, 100 * k]     # i fastest, three values per cell
    p = tmp_path / 'g.sr3'
    with h5py.File(p, 'w') as f:
        f['SpatialProperties/000000/GRID/BLOCKSIZE'] = flat.ravel()
    b = fa.read_block_size(p, ni, nj, nk)
    assert b.shape == (ni, nj, nk, 3)
    assert b[2, 1, 1].tolist() == [2, 10, 100]
