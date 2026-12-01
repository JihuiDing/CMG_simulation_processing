"""Tests for post_delta_cfs.py (tensor rebuild, resolved stresses, delta CFS, tables).

The module was also checked on the param_clustering sr3 files (t0 against
post_fault_slip_analysis.FSA_stress_based_per_cell, frame of the direction vectors):
03_results/2026-10-14_delta_cfs/.

Run from the repo root with:  python -m pytest 02_code/tests
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import post_delta_cfs as dc  # noqa: E402
from post_fault_slip_analysis import StressTransform3D_per_cell  # noqa: E402


def rotation(rng):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return q * np.sign(np.linalg.det(q))


def test_fault_normals():
    n = dc.fault_normals([90, 0, 60], [90, 0, 0])
    assert np.allclose(n[0], [1, 0, 0])            # vertical fault striking N-S
    assert np.allclose(n[1], [0, 0, 1])            # horizontal plane
    # normal is perpendicular to the dip vector (down-dip, towards north here)
    dip_vec = np.array([0, np.cos(np.radians(60)), -np.sin(np.radians(60))])
    assert np.isclose(n[2] @ dip_vec, 0)
    assert np.allclose(np.linalg.norm(n, axis=1), 1)


def test_fault_cell_area():
    b = np.array([[50.0, 40.0, 10.0]] * 3)
    n = dc.fault_normals([90, 0, 90], [90, 0, 0])   # plane x = const, horizontal plane, plane y = const
    assert np.allclose(dc.fault_cell_area(b, n), [40 * 10, 50 * 40, 50 * 10])
    # a plane through a regular grid: the crossed cells' areas add up to the plane area
    rng = np.random.default_rng(0)
    dx, dy, dz = 7.0, 5.0, 3.0
    nrm = dc.fault_normals(38.0, 110.0)
    x, y, z = np.meshgrid(np.arange(200) * dx, np.arange(200) * dy, np.arange(200) * dz, indexing='ij')
    c0 = np.array([700.0, 500.0, 300.0]) + rng.uniform(0, 1, 3)
    half = (np.abs(nrm) * [dx, dy, dz]).sum() / 2          # crossed = centre within half the cell width along n
    crossed = np.abs((x - c0[0]) * nrm[0] + (y - c0[1]) * nrm[1] + (z - c0[2]) * nrm[2]) < half
    inside = (x > 200) & (x < 1200) & (y > 150) & (y < 850) & (z > 100) & (z < 500)
    a = dc.fault_cell_area([dx, dy, dz], nrm)
    # plane area inside the box: horizontal footprint of the box section / |nz|
    xs, ys = np.meshgrid(np.linspace(200, 1200, 801), np.linspace(150, 850, 801), indexing='ij')
    zp = c0[2] - ((xs - c0[0]) * nrm[0] + (ys - c0[1]) * nrm[1]) / nrm[2]
    true = ((zp > 100) & (zp < 500)).mean() * 1000 * 700 / abs(nrm[2])
    assert np.isclose((crossed & inside).sum() * a, true, rtol=0.03)


def test_load_fault_cells_area_column(tmp_path):
    coor = np.full((3, 2, 2, 7), np.nan)
    coor[1, 0, 1, 3:] = [0, 60.0, 90.0, 1234.5]
    np.save(tmp_path / 'c7.npy', coor)
    cells = dc.load_fault_cells(tmp_path / 'c7.npy')
    assert cells['area_m2'].tolist() == [1234.5]
    np.save(tmp_path / 'c6.npy', coor[..., :6])
    assert 'area_m2' not in dc.load_fault_cells(tmp_path / 'c6.npy')


def test_stress_tensor_roundtrip():
    rng = np.random.default_rng(0)
    for _ in range(5):
        R = rotation(rng)
        s = np.sort(rng.uniform(5e3, 4e4, 3))[::-1]           # max, int, min
        S_true = R @ np.diag(s) @ R.T
        w, v = np.linalg.eigh(S_true)                          # ascending
        # sign of the stored vectors is arbitrary: flip them
        S = dc.stress_tensors(w[2], w[1], w[0], -v[:, 2], v[:, 0])
        assert np.allclose(S, S_true)


def test_resolved_stress_matches_fsa_per_cell():
    """Principal axes along (SH, Sh, Sv) as in the existing FSA: same sigma_n and tau."""
    SH, Sh, Sv, SH_azi = 22000.0, 14000.0, 32000.0, 159.3
    dip = np.array([35.0, 45.0, 60.0])
    dip_az = np.array([95.0, 80.0, 110.0])
    a = np.radians(SH_azi)
    v_SH = np.array([np.sin(a), np.cos(a), 0.0])               # east, north, up
    v_Sh = np.array([np.sin(a + np.pi / 2), np.cos(a + np.pi / 2), 0.0])
    S = dc.stress_tensors(Sv, SH, Sh, np.array([0, 0, 1.0]), v_Sh)
    sigma, tau_vec = dc.resolve_on_plane(np.broadcast_to(S, (3, 1, 3, 3)), dc.fault_normals(dip, dip_az))
    sig_ref, tau_ref = StressTransform3D_per_cell(0, SH, Sh, Sv, SH_azi - (dip_az - 90), dip)
    assert np.allclose(sigma[:, 0], sig_ref)
    assert np.allclose(np.linalg.norm(tau_vec, axis=-1)[:, 0], tau_ref)


def test_delta_cfs_pore_pressure_and_shear():
    n = dc.fault_normals([60.0], [90.0])
    S0 = np.diag([15000.0, 20000.0, 30000.0])
    # (1) pore pressure up by 1000 kPa: every effective normal stress down by 1000
    S = np.stack([S0, S0 - 1000 * np.eye(3)])[None]
    r = dc.delta_cfs(S, n, friction_coefficient=0.6)
    assert np.allclose(r['dtau'][0], [0, 0])
    assert np.allclose(r['dsigma_n'][0], [0, -1000])
    assert np.allclose(r['dcfs'][0], [0, 600])                 # towards failure
    # (2) scaling the deviatoric part by 1.1 raises the shear in the initial slip direction
    mean = np.trace(S0) / 3 * np.eye(3)
    S = np.stack([S0, mean + 1.1 * (S0 - mean)])[None]
    r = dc.delta_cfs(S, n, friction_coefficient=0.0)
    tau0 = r['tau'][0, 0]
    assert np.isclose(r['dtau'][0, 1], 0.1 * tau0)
    assert np.isclose(r['dcfs'][0, 1], 0.1 * tau0)


def test_slip_direction_vs_magnitude():
    """A shear change perpendicular to the initial slip direction: zero in slip-direction
    mode (first order), positive magnitude change."""
    n = np.array([[0, 0, 1.0]])                                # horizontal plane
    S0 = np.array([[20000.0, 0, 3000], [0, 20000, 0], [3000, 0, 30000]])  # shear along x
    S1 = S0.copy()
    S1[1, 2] = S1[2, 1] = 1000.0                               # extra shear along y
    S = np.stack([S0, S1])[None]
    r_s = dc.delta_cfs(S, n, friction_coefficient=0.6)
    r_m = dc.delta_cfs(S, n, friction_coefficient=0.6, shear='magnitude')
    assert np.isclose(r_s['dcfs'][0, 1], 0.0)
    assert np.isclose(r_m['dcfs'][0, 1], np.hypot(3000, 1000) - 3000)
    with pytest.raises(ValueError):
        dc.delta_cfs(S, n, shear='rake')


def test_normal_sign_does_not_matter():
    rng = np.random.default_rng(1)
    R = rotation(rng)
    S0 = R @ np.diag([30000.0, 20000.0, 15000.0]) @ R.T
    S1 = S0 + np.array([[-500.0, 200, 300], [200, -800, -100], [300, -100, 400]])
    S = np.stack([S0, S1])[None]
    n = dc.fault_normals([50.0], [100.0])
    a, b = dc.delta_cfs(S, n), dc.delta_cfs(S, -n)
    assert np.allclose(a['dcfs'], b['dcfs']) and np.allclose(a['sigma_n'], b['sigma_n'])


def test_start_date():
    dates = ['2030-01-01', '2040-01-01', '2050-01-01', '2060-01-01']
    assert dc.start_index(dates) == 0
    assert dc.start_index(dates, '2040-01-01') == 1
    with pytest.raises(ValueError, match='not a grid-output date'):
        dc.start_index(dates, '2045-01-01')
    with pytest.raises(ValueError, match='last grid-output date'):
        dc.start_index(dates, '2060-01-01')
    # delta CFS relative to the second time: pore pressure rises 1000 kPa per decade
    n = dc.fault_normals([60.0], [90.0])
    S0 = np.diag([15000.0, 20000.0, 30000.0])
    S = np.stack([S0 - 1000 * t * np.eye(3) for t in range(4)])[None]
    r = dc.delta_cfs(S, n, friction_coefficient=0.6, ref_index=1)
    assert np.allclose(r['dcfs'][0], [-600, 0, 600, 1200])
    cells = pd.DataFrame({'i': [0], 'j': [0], 'k': [0], 'fault_id': [0]})
    t = dc.fault_max_table(r, cells, dates, 'case1', ref_index=1)
    assert t['date'].tolist() == ['2050-01-01', '2060-01-01']
    assert (t['start_date'] == '2040-01-01').all()
    assert np.allclose(t['max_dCFS_MPa'], [0.6, 1.2])


def test_fault_max_table_and_summary():
    cells = pd.DataFrame({'i': [0, 1, 2, 3], 'j': [5, 5, 6, 6], 'k': [4, 4, 9, 9],
                          'fault_id': [0, 0, 1, 1]})
    dcfs = np.array([[0, 100, 50], [0, 300, 20], [0, -10, 900], [0, 40, 30]], float)
    res = {'dcfs': dcfs, 'dtau': dcfs / 2, 'dsigma_n': -dcfs}
    dates = ['2030-01-01', '2040-01-01', '2060-01-01']
    t = dc.fault_max_table(res, cells, dates, 'case7')
    assert len(t) == 4                                         # 2 faults x 2 times after t0
    r = t[(t.fault_id == 0) & (t.date == '2040-01-01')].iloc[0]
    assert np.isclose(r['max_dCFS_MPa'], 0.3) and (r['i'], r['j'], r['k']) == (2, 6, 5)
    s = dc.summarize_cases({7: t, 8: t[t.date < '2060-01-01']}, [7, 8, 9], end_date='2060-01-01',
                           skip_cases={9: 'sr3 has NUL blocks'})
    s = s.set_index('case')
    assert s.loc[7, 'start_date'] == '2030-01-01'
    assert np.isclose(s.loc[7, 'fault0_max_dCFS_MPa'], 0.3) and s.loc[7, 'fault0_date'] == '2040-01-01'
    assert np.isclose(s.loc[7, 'fault1_max_dCFS_MPa'], 0.9) and s.loc[7, 'fault1_ijk'] == '3-7-10'
    assert np.isclose(s.loc[7, 'max_dCFS_MPa'], 0.9) and s.loc[7, 'dcfs_note'] == ''
    assert np.isnan(s.loc[8, 'max_dCFS_MPa']) and 'short of 2060-01-01' in s.loc[8, 'dcfs_note']
    assert s.loc[9, 'dcfs_note'] == 'skipped: sr3 has NUL blocks'
