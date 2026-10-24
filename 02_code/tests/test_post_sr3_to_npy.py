"""Tests for post_sr3_to_npy.py on small synthetic sr3-like HDF5 files.

Run from the repo root with:  python -m pytest 02_code/tests
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import post_sr3_to_npy as s2n  # noqa: E402

NI, NJ, NK = 3, 2, 2
# active cells, 1-based natural index (i fastest); cells 2 and 7 are inactive
IPSTCS = np.array([1, 3, 4, 5, 6, 8, 9, 10, 11, 12])


def make_sr3(path, steps=('000000', '000005'), props=('PRES', 'TEMP', 'SW'), drop=None):
    """Write a minimal file with the sr3 layout used by post_sr3_to_npy."""
    with h5py.File(path, 'w') as f:
        g = f.create_group('General')
        g['MasterTimeTable'] = np.array(
            [(i, float(i) * 10, 20300101 + i) for i in range(6)],
            dtype=[('Index', '<u4'), ('Offset in days', '<f8'), ('Date', '<f8')])
        g['NameRecordTable'] = np.array(
            [(b'PRES', b'3|'), (b'TEMP', b'2|'), (b'SW', b''), (b'PERMI', b'6|')],
            dtype=[('Keyword', 'S23'), ('Dimensionality', 'S18')])
        g['UnitsTable'] = np.array(
            [(2, b'Temperature', b'K', b'C'), (3, b'Pressure', b'kPa', b'kPa'),
             (6, b'Permeability', b'm2', b'md')],
            dtype=[('Index', 'u1'), ('Dimensionality', 'S28'), ('Internal Unit', 'S20'),
                   ('Output Unit', 'S20')])
        g['UnitConversionTable'] = np.array(
            [(2, b'C', 1.0, 0.0), (2, b'F', 5 / 9, -160 / 9), (2, b'K', 1.0, -273.15),
             (3, b'kPa', 1.0, 0.0), (6, b'md', 1.0, 0.0), (6, b'm2', 1e15, 0.0)],
            dtype=[('Dimensionality', 'i1'), ('Unit Name', 'S21'), ('Gain', '<f8'), ('Offset', '<f8')])
        for t, key in enumerate(steps):
            sg = f.create_group(f'SpatialProperties/{key}')
            if t == 0:
                grid = sg.create_group('GRID')
                grid['IPSTCS'] = IPSTCS
                grid['IGNTID'], grid['IGNTJD'], grid['IGNTKD'] = [NI], [NJ], [NK]
            if t == 0:
                # static property: written at the first time only, stored in m2
                sg.create_dataset('PERMI', data=(IPSTCS * 1e-15).astype(np.float32), compression='gzip')
            for p in props:
                if drop == (key, p):
                    continue
                # value encodes the natural cell index and the time step
                sg.create_dataset(p, data=(IPSTCS * 100 + t).astype(np.float32), compression='gzip')
    return path


def test_mapping_units_and_times(tmp_path):
    sr3 = make_sr3(tmp_path / 'case1.sr3')
    res, times = s2n.sr3_to_npy(sr3, ['PRES', 'TEMP', 'SW'], expected_shape=(NI, NJ, NK),
                                expected_active=IPSTCS.size, dtype=None)
    assert [t[1] for t in times] == [0, 5] and [t[2] for t in times] == [0.0, 50.0]
    pres = res['PRES']
    assert pres.shape == (NI, NJ, NK, 2)
    for n in range(1, NI * NJ * NK + 1):
        i, j, k = (n - 1) % NI, ((n - 1) // NI) % NJ, (n - 1) // (NI * NJ)
        expected = [n * 100 + t for t in range(2)] if n in IPSTCS else [0, 0]
        assert list(pres[i, j, k]) == expected
    # TEMP stored in K, returned in C; inactive cells stay 0
    assert np.isclose(res['TEMP'][0, 0, 0, 1], 101 - 273.15)
    assert res['TEMP'][1, 0, 0, 0] == 0
    assert np.array_equal(res['SW'], pres)  # dimensionless: no conversion


def test_unit_conversion_from_tables(tmp_path):
    sr3 = make_sr3(tmp_path / 'case1.sr3')
    with h5py.File(sr3, 'r') as f:
        assert s2n.get_unit_conversion(f, 'TEMP') == (1.0, -273.15, 'K', 'C')
        assert s2n.get_unit_conversion(f, 'PRES') == (1.0, 0.0, 'kPa', 'kPa')


def test_missing_property_at_a_time_step_raises(tmp_path):
    sr3 = make_sr3(tmp_path / 'case1.sr3', drop=('000005', 'TEMP'))
    with pytest.raises(KeyError, match='TEMP missing'):
        s2n.sr3_to_npy(sr3, ['TEMP'])


def test_static_property_has_one_time_step(tmp_path):
    sr3 = make_sr3(tmp_path / 'case1.sr3')
    res, times = s2n.sr3_to_npy(sr3, ['PERMI', 'PRES'], dtype=None)
    assert res['PERMI'].shape == (NI, NJ, NK, 1) and res['PRES'].shape == (NI, NJ, NK, 2)
    assert np.isclose(res['PERMI'][2, 0, 0, 0], 3.0)  # cell 3: 3e-15 m2 -> 3 md
    assert res['PERMI'][1, 0, 0, 0] == 0  # inactive
    # a property not listed as static must be present at every time
    with pytest.raises(KeyError, match='static_properties'):
        s2n.sr3_to_npy(sr3, ['PERMI'], static_properties=())


def test_wrong_shape_or_active_count_raises(tmp_path):
    sr3 = make_sr3(tmp_path / 'case1.sr3')
    with pytest.raises(ValueError, match='grid'):
        s2n.sr3_to_npy(sr3, ['PRES'], expected_shape=(NI, NJ, NK + 1))
    with pytest.raises(ValueError, match='active cells'):
        s2n.sr3_to_npy(sr3, ['PRES'], expected_active=IPSTCS.size + 1)


def test_nul_damaged_chunk_raises_and_writes_nothing(tmp_path):
    sr3 = make_sr3(tmp_path / 'case1.sr3')
    with h5py.File(sr3, 'r') as f:
        chunk = f['SpatialProperties/000005/PRES'].id.get_chunk_info(0)
        offset, size = chunk.byte_offset, chunk.size
    data = bytearray(sr3.read_bytes())
    data[offset:offset + size] = bytes(size)  # what a NUL block does to a gzip chunk
    sr3.write_bytes(bytes(data))
    out = tmp_path / 'npy'
    with pytest.raises(RuntimeError, match='could not read'):
        s2n.extract_case_sr3(tmp_path, 'case1', ['TEMP', 'PRES'], out, n_retries=0)
    assert not list(out.glob('*.npy'))


def test_extract_case_writes_npy_and_times(tmp_path):
    make_sr3(tmp_path / 'case7.sr3')
    out = tmp_path / 'npy'
    written = s2n.extract_case_sr3(tmp_path, 'case7', ['PRES', 'TEMP'], out,
                                   copy_local_first=True, dtype=np.float32)
    a = np.load(written['TEMP'])
    assert a.dtype == np.float32 and a.shape == (NI, NJ, NK, 2)
    assert (out / 'case7_times.csv').read_text().splitlines() == [
        'time_index,days,date', '0,0.000000,20300101.000000', '5,50.000000,20300106.000000']


def test_float16_and_other_dtypes_rejected(tmp_path):
    sr3 = make_sr3(tmp_path / 'case1.sr3')
    out = tmp_path / 'npy'
    with pytest.raises(ValueError, match='float16 is not allowed'):
        s2n.extract_case_sr3(tmp_path, 'case1', ['PRES'], out, dtype=np.float16)
    with pytest.raises(ValueError, match='float16 is not allowed'):
        s2n.sr3_to_npy(sr3, ['PRES'], dtype='float16')
    with pytest.raises(ValueError, match='not supported'):
        s2n.sr3_to_npy(sr3, ['PRES'], dtype=np.int32)
    assert not out.exists() or not list(out.iterdir())
    for ok in (np.float32, np.float64, None):
        s2n.check_dtype(ok)


def test_npz_is_lossless_and_replaces_npy(tmp_path):
    make_sr3(tmp_path / 'case1.sr3')
    out = tmp_path / 'out'
    s2n.extract_case_sr3(tmp_path, 'case1', ['PRES', 'TEMP'], out, file_format='npy')
    ref = s2n.load_extracted(out, 'case1', 'TEMP')
    written = s2n.extract_case_sr3(tmp_path, 'case1', ['PRES', 'TEMP'], out, file_format='npz')
    assert written['TEMP'].suffix == '.npz'
    assert not (out / 'case1_TEMP.npy').exists()  # other format removed
    a = s2n.load_extracted(out, 'case1', 'TEMP')
    assert a.dtype == ref.dtype and np.array_equal(a, ref)
    with pytest.raises(ValueError, match='file_format'):
        s2n.extract_case_sr3(tmp_path, 'case1', ['PRES'], out, file_format='h5')


def test_load_extracted_refuses_two_versions(tmp_path):
    np.save(tmp_path / 'case1_PRES.npy', np.zeros(2))
    np.savez_compressed(tmp_path / 'case1_PRES.npz', data=np.ones(2))
    with pytest.raises(ValueError, match='both'):
        s2n.load_extracted(tmp_path, 'case1', 'PRES')
    with pytest.raises(FileNotFoundError):
        s2n.load_extracted(tmp_path, 'case1', 'TEMP')
