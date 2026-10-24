#!/usr/bin/env python3
"""
Extract grid properties from CMG sr3 files directly with h5py, without CMG Results Report.

Output is the same as post_CMG2npy_robust (one npy per case and property, shape
(n_i, n_j, n_k, n_time), zeros in inactive cells, values in the output units of
the run, e.g. TEMP in C), but:

  1. No Report.exe, rwd or rwo files: the sr3 is HDF5 and is read directly
     (about 1 s per case for 5 properties, against about 40 s with Report.exe).
  2. Values are the stored float32 values, not values rounded by *PRECISION.
  3. A damaged sr3 raises an error. The datasets are gzip-chunked, so a chunk
     overwritten with NUL bytes cannot be decompressed. Report.exe hides the same
     damage: it writes an empty rwo, or zeros for one time step (case14 of
     sim_gen_000, see 03_results/2026-10-12_post2_robust_check/).
  4. Every time step is checked: each requested property must exist at every
     grid-output time (or, for static properties such as PERMI and POROS, at the
     first time only) and have one finite value per active cell.
  5. Storage: float32 (lossless against the sr3) or float64; float16 is rejected
     (see check_dtype). file_format='npz' writes compressed files, lossless and about
     2.3x smaller; load_extracted() reads either format.

sr3 layout used (undocumented by CMG, checked against STARS 2025.20, sr3 version 1.0.8):
  SpatialProperties/<time index>/<PROP>   values on active cells, float32
  SpatialProperties/000000/GRID/IPSTCS    1-based natural cell index of each active
                                          cell (i fastest, then j, then k; CMG order)
  SpatialProperties/000000/GRID/IGNTID, IGNTJD, IGNTKD   n_i, n_j, n_k
  General/MasterTimeTable                 time index -> days, date (YYYYMMDD.fraction)
  General/NameRecordTable                 keyword -> dimensionality, e.g. b'2|' = temperature
  General/UnitsTable                      dimensionality -> internal and output unit
  General/UnitConversionTable             unit -> gain, offset to the first unit of
                                          that dimensionality: base = value*gain + offset

Validated against Report.exe (post_CMG2npy_robust) on 18 cases of sim_gen_000:
see 03_results/2026-10-12_sr3_h5py_extractor/.
"""

import hashlib
import shutil
import tempfile
import time
from pathlib import Path

import h5py
import numpy as np

# grid properties STARS writes at the first grid-output time only (checked in
# sim_gen_000 case1); extracted with a single time step, as Report.exe does
STATIC_PROPERTIES = ('PERMI', 'PERMJ', 'PERMK', 'POROS', 'MODBVOL')

# output file formats: 'npy' (np.save) or 'npz' (np.savez_compressed, array under NPZ_KEY).
# npz is lossless and about 2.3x smaller here (most of each array is inactive-cell zeros),
# but cannot be memory-mapped. Read either with load_extracted().
FILE_FORMATS = ('npy', 'npz')
NPZ_KEY = 'data'


def check_dtype(dtype):
    """
    Allow only float32 (default; what the sr3 stores, so lossless) and float64 / None.

    float16 is rejected. Its step is 16 kPa above 16384 and 32 kPa above 32768, so every
    stress and pressure value gets an error of 8-16 kPa and a change between two times up
    to about 30 kPa, the size of the stress changes a fault slip analysis looks for. Its
    maximum, 65504, is also close to the stresses here (STRESMXP up to 57065 kPa in
    sim_gen_000), so larger values would become inf. See
    03_results/2026-10-12_sr3_h5py_extractor/README.md.
    """
    if dtype is None:
        return
    dt = np.dtype(dtype)
    if dt == np.float16:
        raise ValueError(
            "float16 is not allowed: its resolution at stresses/pressures of 16-65 MPa is "
            "16-32 kPa, and values above 65504 overflow to inf. Use np.float32 (lossless "
            "against the sr3), and file_format='npz' to reduce file size without loss.")
    if dt not in (np.dtype(np.float32), np.dtype(np.float64)):
        raise ValueError(f"dtype {dt} is not supported; use np.float32 or np.float64")


def _decode(x):
    return x.decode().strip() if isinstance(x, bytes) else str(x).strip()


def get_unit_conversion(sr3_file, property):
    """
    Return (gain, offset, internal_unit, output_unit) to convert a property from the
    internal unit stored in the sr3 to the output unit of the run:
    output = stored * gain + offset. Dimensionless properties return (1, 0, '', '').
    """
    general = sr3_file['General']
    names = general['NameRecordTable'][:]
    rows = [r for r in names if _decode(r['Keyword']) == property]
    if not rows:
        raise KeyError(f"{property} not in NameRecordTable")
    dim = _decode(rows[0]['Dimensionality'])
    if dim == '':
        return 1.0, 0.0, '', ''
    if not dim.endswith('|') or not dim[:-1].isdigit():
        # compound units (e.g. ratios) are not needed here; do not guess
        raise NotImplementedError(f"{property}: compound dimensionality '{dim}' not supported")
    dim = int(dim[:-1])

    units = {int(r['Index']): (_decode(r['Internal Unit']), _decode(r['Output Unit']))
             for r in general['UnitsTable'][:]}
    internal, output = units[dim]
    conv = {}
    for r in general['UnitConversionTable'][:]:
        if int(r['Dimensionality']) == dim:
            conv.setdefault(_decode(r['Unit Name']), (float(r['Gain']), float(r['Offset'])))
    g_in, o_in = conv[internal]
    g_out, o_out = conv[output]
    # internal -> base -> output
    gain = g_in / g_out
    offset = (o_in - o_out) / g_out
    return gain, offset, internal, output


def get_grid_times(sr3_file):
    """
    Return the grid-output times as a list of (time key, time index, days, date).
    """
    table = sr3_file['General/MasterTimeTable'][:]
    by_index = {int(r['Index']): (float(r['Offset in days']), float(r['Date'])) for r in table}
    keys = sorted(k for k in sr3_file['SpatialProperties'] if k.isdigit())
    return [(k, int(k), *by_index[int(k)]) for k in keys]


def sr3_to_npy(
    sr3_path: str,
    property_list: list,
    expected_shape: tuple = None,
    expected_active: int = None,
    convert_units: bool = True,
    dtype = np.float32,
    static_properties: tuple = STATIC_PROPERTIES,
    ):
    """
    Read grid properties from one sr3 file.

    Args:
        sr3_path        : path to caseN.sr3 (or caseN.gmch.sr3)
        property_list   : CMG keywords, e.g. ['STRESMXP', 'PRES', 'TEMP']
        expected_shape  : (n_i, n_j, n_k) to assert against, e.g. (139, 248, 23)
        expected_active : number of active cells to assert against, e.g. 401735
        convert_units   : convert from the internal unit to the output unit of the
                          run (as Report.exe does; e.g. TEMP K -> C)
        dtype           : storage type of the returned arrays. The sr3 stores float32,
                          so float32 loses nothing. np.float64 or None give float64.
                          float16 is rejected (see check_dtype)
        static_properties : properties written at the first grid-output time only;
                          they are returned with a single time step

    Returns:
        results : dict {property: array of shape (n_i, n_j, n_k, n_time)}, zeros in
                  inactive cells. n_time is the number of grid-output times, or 1 for a
                  static property, as in the Report.exe output
        times   : list of (time key, time index, days, date) of the grid outputs
    """
    check_dtype(dtype)
    sr3_path = Path(sr3_path)
    if not sr3_path.is_file():
        raise FileNotFoundError(f"Case not found: {sr3_path}")

    with h5py.File(sr3_path, 'r') as f:
        sp = f['SpatialProperties']
        grid = sp['000000/GRID']
        n_i, n_j, n_k = (int(grid[k][0]) for k in ('IGNTID', 'IGNTJD', 'IGNTKD'))
        if expected_shape is not None and (n_i, n_j, n_k) != tuple(expected_shape):
            raise ValueError(f"{sr3_path.name}: grid {(n_i, n_j, n_k)} does not match "
                             f"expected {tuple(expected_shape)}")

        cell_index = grid['IPSTCS'][:].astype(np.int64) - 1
        n_active = cell_index.size
        if expected_active is not None and n_active != expected_active:
            raise ValueError(f"{sr3_path.name}: {n_active} active cells, expected {expected_active}")
        if cell_index.min() < 0 or cell_index.max() >= n_i * n_j * n_k or \
                np.unique(cell_index).size != n_active:
            raise ValueError(f"{sr3_path.name}: IPSTCS is not a valid set of cell indices")

        times = get_grid_times(f)
        out_dtype = np.float64 if dtype is None else dtype

        results = {}
        for property in property_list:
            gain, offset = 1.0, 0.0
            if convert_units:
                gain, offset, _, _ = get_unit_conversion(f, property)

            # dynamic properties (PRES, TEMP, stresses, ...) must be present at every
            # grid-output time. Static ones are written at the first time only and give a
            # single time step, as in Report.exe. The static set is explicit: with two
            # output times, a dynamic property lost at the last one would otherwise look static.
            if property in static_properties:
                prop_times = times[:1]
            else:
                prop_times = times
            for key, _, days, _ in prop_times:
                if property not in sp[key].keys():
                    hint = (f" If {property} is written at the first time only, add it to "
                            f"static_properties.") if key != times[0][0] else ""
                    raise KeyError(f"{sr3_path.name}: {property} missing at time {days} days "
                                   f"({key}).{hint}")

            flat = np.zeros((len(prop_times), n_i * n_j * n_k), dtype=out_dtype)
            for t, (key, _, days, _) in enumerate(prop_times):
                name = f'{key}/{property}'
                # a damaged gzip chunk raises here (OSError) instead of returning zeros
                values = sp[name][:].astype(np.float64)
                if values.size != n_active:
                    raise ValueError(f"{sr3_path.name}: {name} has {values.size} values, "
                                     f"expected {n_active}")
                if not np.isfinite(values).all():
                    raise ValueError(f"{sr3_path.name}: {name} has non-finite values")
                flat[t, cell_index] = values * gain + offset

            # natural order (i fastest) -> (n_i, n_j, n_k, n_time), as CMG_rwo2npy
            results[property] = flat.reshape(len(prop_times), n_k, n_j, n_i).transpose(3, 2, 1, 0)

    return results, times


def _md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 24), b''):
            h.update(block)
    return h.hexdigest()


def copy_verified(src, dst, n_tries: int = 3):
    """
    Copy a file and check that the copy has the same md5 as the source.

    A size check is not enough: copies over the Z: (Oak SMB) mount can replace
    1 MiB blocks with NUL bytes without changing the size (see 00_project/FACTS.md).
    """
    for _ in range(n_tries):
        shutil.copyfile(src, dst)
        if _md5(src) == _md5(dst):
            return
    raise IOError(f"{Path(src).name}: copy does not match the source after {n_tries} tries")


def extract_case_sr3(
    sr3_folder_path: str,
    case_name: str,
    property_list: list,
    save_folder_path: str,
    sim_results_file_format: str = 'sr3',
    expected_shape: tuple = None,
    expected_active: int = None,
    convert_units: bool = True,
    dtype = np.float32,
    copy_local_first: bool = False,
    local_work_dir: str = None,
    n_retries: int = 2,
    save_times: bool = True,
    static_properties: tuple = STATIC_PROPERTIES,
    file_format: str = 'npy',
    ):
    """
    Extract one case to <save_folder_path>/<case_name>_<property>.npy (or .npz).

    The properties are all read and checked before any file is written, so a damaged
    case leaves no partial output.

    Args (beyond sr3_to_npy):
        file_format      : 'npy' (default) or 'npz' (compressed, lossless, about 2.3x
                           smaller; array stored under NPZ_KEY). Writing one format removes
                           a file of the other format for the same case and property, so a
                           folder never holds two versions. Read either with load_extracted
        copy_local_first : copy the sr3 to local disk first (md5-verified). Reads over
                           the Z: share can fail transiently.
        local_work_dir   : where to put the local copy; None uses the system temp dir
        n_retries        : extra attempts after a read error. A transient read error
                           goes away on retry; a damaged file fails every time
        save_times       : also write <case_name>_times.csv (time index, days, date of
                           every grid output; a static property has the first one only)
        static_properties: see sr3_to_npy

    Returns a dict {property: output path}.
    """
    check_dtype(dtype)
    if file_format not in FILE_FORMATS:
        raise ValueError(f"file_format must be one of {FILE_FORMATS}, got {file_format!r}")
    src = Path(sr3_folder_path) / f"{case_name}.{sim_results_file_format}"
    if not src.is_file():
        raise FileNotFoundError(f"Case not found: {src}")
    save_folder_path = Path(save_folder_path)
    save_folder_path.mkdir(parents=True, exist_ok=True)

    last_error = None
    for attempt in range(n_retries + 1):
        tmp_ctx = None
        try:
            path = src
            if copy_local_first:
                if local_work_dir is None:
                    tmp_ctx = tempfile.TemporaryDirectory()
                    work = Path(tmp_ctx.name)
                else:
                    work = Path(local_work_dir)
                    work.mkdir(parents=True, exist_ok=True)
                path = work / src.name
                copy_verified(src, path)
            results, times = sr3_to_npy(path, property_list, expected_shape=expected_shape,
                                        expected_active=expected_active,
                                        convert_units=convert_units, dtype=dtype,
                                        static_properties=static_properties)
            break
        except (OSError, KeyError, RuntimeError) as e:
            # OSError: unreadable chunk or file; KeyError/RuntimeError: unreadable object header
            last_error = e
            if attempt < n_retries:
                time.sleep(1)
        finally:
            if copy_local_first:
                if tmp_ctx is not None:
                    tmp_ctx.cleanup()
                else:
                    (Path(local_work_dir) / src.name).unlink(missing_ok=True)
    else:
        raise RuntimeError(f"could not read {src.name} after {n_retries + 1} "
                           f"attempts ({type(last_error).__name__}: {last_error}). "
                           f"The sr3 is probably damaged; check it with "
                           f"02_code/scripts/qc_scan_sr3_integrity.py") from last_error

    written = {}
    other_format = 'npz' if file_format == 'npy' else 'npy'
    for property, array in results.items():
        out = save_folder_path / f"{case_name}_{property}.{file_format}"
        if file_format == 'npy':
            np.save(out, array)
        else:
            np.savez_compressed(out, **{NPZ_KEY: array})
        (save_folder_path / f"{case_name}_{property}.{other_format}").unlink(missing_ok=True)
        written[property] = out
    if save_times:
        with open(save_folder_path / f"{case_name}_times.csv", 'w') as fh:
            fh.write("time_index,days,date\n")
            for _, index, days, date in times:
                fh.write(f"{index},{days:.6f},{date:.6f}\n")
    return written


def load_extracted(save_folder_path, case_name, property, mmap_mode=None):
    """
    Load an extracted array, whichever format it was saved in.

    Reads <case_name>_<property>.npy (memory-mapped if mmap_mode is given) or .npz.
    Raises if neither exists, or if both exist (written by different runs).
    """
    base = Path(save_folder_path) / f"{case_name}_{property}"
    npy, npz = base.with_suffix('.npy'), base.with_suffix('.npz')
    if npy.exists() and npz.exists():
        raise ValueError(f"both {npy.name} and {npz.name} exist; delete the outdated one")
    if npy.exists():
        return np.load(npy, mmap_mode=mmap_mode)
    if npz.exists():
        with np.load(npz) as z:
            return z[NPZ_KEY]
    raise FileNotFoundError(f"{base}.npy/.npz not found")
