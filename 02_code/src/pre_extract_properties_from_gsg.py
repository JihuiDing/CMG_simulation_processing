import re
import struct
import numpy as np
from pathlib import Path
from typing import Dict, Optional, Union

# A GSG file is the binary property input that Petrel writes for Intersect, one file per
# property (e.g. JD_GEOTHERMAL_122_POROSITY.GSG). All numbers are little-endian:
#   bytes 0-15   'GSG000_b\r\n1\n2\r34' (tag and line-ending test characters)
#   bytes 16-19  01 02 03 04 (byte-order marker)
#   ...          producer ('PetrelForIx') and version ('2024') as length-prefixed strings
#   ...          int32 4, 'PROP', int32, int32, then the property name as a length-prefixed string
#   ...          4-byte type tag 'ca  ', int32, int32, int32 count, then count float32 values
#   ...          trailer starting with int32 10, 'CASE_PROPS' (property name and an index)
# The values are given for the active cells only, in the same order as the FINIT arrays,
# so they are placed in the grid with ACTID.
MAGIC = b"GSG000_b"
BYTE_ORDER_MARK = b"\x01\x02\x03\x04"
PROP_SECTION = struct.pack("<i", 4) + b"PROP"
TRAILER_START = struct.pack("<i", 10) + b"CASE_PROPS"
ZERO_BLOCK = 4096  # bytes; a run of zero bytes this long in the values suggests a zero-filled (corrupted) block


def _read_string(data: bytes, pos: int):
    (n,) = struct.unpack_from("<i", data, pos)
    if not 0 < n < 256:
        raise ValueError(f"unexpected string length {n} at byte {pos}")
    return data[pos + 4: pos + 4 + n].decode("ascii"), pos + 4 + n


def read_gsg(
        file_path: Union[str, Path],
        expected_count: Optional[int] = None,
        check_zero_blocks: bool = True,
        as_decimal: bool = True
        ) -> np.ndarray:
    """
    Read the values of a Petrel/Intersect GSG property file.

    Args:
        file_path: path to the .GSG file
        expected_count: number of values expected (number of active cells); None skips the check
        check_zero_blocks: raise if the values contain a run of >= 4096 zero bytes, the
                           signature of the zero-filled blocks seen in copies made over Z:
        as_decimal: convert each float32 to the shortest decimal that reads back to the same
                    float32 (0.001 instead of 0.0010000000474974513); False returns the raw values
    Returns:
        np.ndarray: float64 values for the active cells
    """
    file_path = Path(file_path)
    data = file_path.read_bytes()
    name = file_path.name

    if data[:len(MAGIC)] != MAGIC or data[16:20] != BYTE_ORDER_MARK:
        raise ValueError(f"{name} is not a little-endian GSG file")

    pos = data.find(PROP_SECTION, 20)
    if pos == -1:
        raise ValueError(f"{name}: 'PROP' section not found")
    pos += len(PROP_SECTION) + 8                      # skip two int32 after 'PROP'
    prop_name, pos = _read_string(data, pos)
    tag = data[pos: pos + 4]
    if tag != b"ca  ":
        raise ValueError(f"{name}: unexpected type tag {tag!r} after property name {prop_name!r}")
    (count,) = struct.unpack_from("<i", data, pos + 12)
    start = pos + 16
    end = start + 4 * count
    if count <= 0:
        raise ValueError(f"{name}: invalid value count {count}")
    if end > len(data):
        raise ValueError(f"{name}: file truncated, {count} values declared but only {(len(data) - start) // 4} present")
    if expected_count is not None and count != expected_count:
        raise ValueError(f"{name}: {count} values, expected {expected_count}")
    if data[end: end + len(TRAILER_START)] != TRAILER_START:
        raise ValueError(f"{name}: trailer not found after {count} values (file truncated or not float32?)")

    if check_zero_blocks:
        run = re.search(b"\x00{%d,}" % ZERO_BLOCK, data[start:end])
        if run:
            raise ValueError(f"{name}: {run.end() - run.start():,} zero bytes at byte {start + run.start():,} "
                             f"(zero-filled block, file probably corrupted during copy)")

    values = np.frombuffer(data, dtype="<f4", count=count, offset=start)
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{name}: NaN or Inf values")
    if as_decimal:
        return values.astype(str).astype(np.float64)
    return values.astype(np.float64)


def extract_properties_from_gsg(
        case_folder: Union[str, Path],
        case_name: str,
        gsg_property_map: Dict[str, str],
        expected_count: Optional[int] = None,
        check_zero_blocks: bool = True
        ) -> Dict[str, np.ndarray]:
    """
    Extract active-cell property arrays of one realization from its GSG files.

    Args:
        case_folder: realization folder (e.g. .../JD_GEOTHERMAL_122)
        case_name: realization name, the prefix of the GSG files (e.g. 'JD_GEOTHERMAL_122')
        gsg_property_map: output keyword -> GSG property name,
                          e.g. {'PORO': 'POROSITY', 'PERMX': 'PERM_I'} reads <case_name>_POROSITY.GSG as PORO
        expected_count: number of active cells (length of ACTID); None skips the check
        check_zero_blocks: see read_gsg
    Returns:
        dict: keyword -> active-cell values (same order as the FINIT arrays / ACTID)
    """
    case_folder = Path(case_folder)
    properties = {}
    for key, gsg_name in gsg_property_map.items():
        file_path = case_folder / f"{case_name}_{gsg_name}.GSG"
        if not file_path.exists():
            raise ValueError(f"{file_path.name} not found")
        properties[key] = read_gsg(file_path, expected_count=expected_count, check_zero_blocks=check_zero_blocks)
    return properties
