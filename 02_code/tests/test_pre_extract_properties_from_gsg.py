"""Tests for pre_extract_properties_from_gsg.py on synthetic GSG files with the Petrel layout.

Run from the repo root with:  python -m pytest 02_code/tests
"""
import struct
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pre_extract_properties_from_gsg import extract_properties_from_gsg, read_gsg  # noqa: E402


def s(text):
    return struct.pack("<i", len(text)) + text.encode("ascii")


def gsg_bytes(values, prop_name="POROSITY_GRFS", file_name="POROSITY", count=None):
    values = np.asarray(values, dtype="<f4")
    count = values.size if count is None else count
    header = (b"GSG000_b\r\n1\n2\r34" + b"\x01\x02\x03\x04" + struct.pack("<ii", 1, 1)
              + s("PetrelForIx") + s("2024") + b"\x00" * 12 + struct.pack("<i", 1)
              + s("PROP") + struct.pack("<ii", 0, 1) + s(prop_name)
              + b"ca  " + struct.pack("<ii", 1, 0) + struct.pack("<i", count))
    trailer = s("CASE_PROPS") + b"\x00" * 4 + b"s   " + struct.pack("<ii", 0, 1) + b"ca  s   " + s(file_name) + b"g   "
    return header + values.tobytes() + trailer


def write(tmp_path, data, name="CASE_1_POROSITY.GSG"):
    p = tmp_path / name
    p.write_bytes(data)
    return p


def test_read_values(tmp_path):
    p = write(tmp_path, gsg_bytes([0.001, 0.1234567, 0.2]))
    v = read_gsg(p, expected_count=3)
    np.testing.assert_array_equal(v, [0.001, 0.1234567, 0.2])   # shortest decimals, not 0.0010000000474974513
    raw = read_gsg(p, as_decimal=False)
    np.testing.assert_array_equal(raw, np.array([0.001, 0.1234567, 0.2], dtype=np.float32).astype(np.float64))


def test_name_length_varies(tmp_path):
    p = write(tmp_path, gsg_bytes([1e-5, 5000.0], prop_name="PERMX", file_name="PERM_I"), "CASE_1_PERM_I.GSG")
    np.testing.assert_array_equal(read_gsg(p), [1e-5, 5000.0])


def test_wrong_count_rejected(tmp_path):
    p = write(tmp_path, gsg_bytes([0.1, 0.2, 0.3]))
    with pytest.raises(ValueError, match="3 values, expected 4"):
        read_gsg(p, expected_count=4)


def test_truncated_file_rejected(tmp_path):
    p = write(tmp_path, gsg_bytes([0.1, 0.2, 0.3])[:-60])      # values cut off
    with pytest.raises(ValueError, match="file truncated"):
        read_gsg(p)
    p = write(tmp_path, gsg_bytes([0.1, 0.2, 0.3])[:-50])      # values complete, trailer (54 bytes) cut off
    with pytest.raises(ValueError, match="trailer not found"):
        read_gsg(p)


def test_not_gsg_rejected(tmp_path):
    p = write(tmp_path, b"not a gsg file" + b"\x00" * 100)
    with pytest.raises(ValueError, match="not a little-endian GSG file"):
        read_gsg(p)


def test_zero_block_rejected(tmp_path):
    values = np.full(3000, 0.1)
    values[1000:2100] = 0.0          # 4400 zero bytes, like a zero-filled block
    p = write(tmp_path, gsg_bytes(values))
    with pytest.raises(ValueError, match="zero-filled block"):
        read_gsg(p)
    assert read_gsg(p, check_zero_blocks=False).size == 3000


def test_extract_properties_from_gsg(tmp_path):
    write(tmp_path, gsg_bytes([0.1, 0.2]), "CASE_1_POROSITY.GSG")
    write(tmp_path, gsg_bytes([10.0, 20.0], prop_name="PERMX", file_name="PERM_I"), "CASE_1_PERM_I.GSG")
    out = extract_properties_from_gsg(tmp_path, "CASE_1", {"PORO": "POROSITY", "PERMX": "PERM_I"}, expected_count=2)
    np.testing.assert_array_equal(out["PORO"], [0.1, 0.2])
    np.testing.assert_array_equal(out["PERMX"], [10.0, 20.0])
    with pytest.raises(ValueError, match="CASE_1_TEMPERATURE.GSG not found"):
        extract_properties_from_gsg(tmp_path, "CASE_1", {"TEMP": "TEMPERATURE"})
