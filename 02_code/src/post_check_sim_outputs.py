#!/usr/bin/env python3
"""
Check CMG STARS simulation outputs before post-processing.

Two independent checks per case:

  1. .out file (text log of the run): did the run finish normally, how far did it
     get (date of the last FIELD summary), and the cumulative injection vs production
     water mismatch (%) from the last 'GROUP "FIELD" SUMMARY' block:
         mismatch % = |cum_inj - cum_prod| / cum_inj * 100
     (moved unchanged from the original check_out_files notebook, archived as
     02_code/notebooks/archive/261013_post1_check_out_files.ipynb)

  2. sr3 file (HDF5 results): is the file intact and readable?
       - 1 MiB-aligned all-NUL blocks: the damage pattern of copies over the Z: (Oak
         SMB) mount (00_project/FACTS.md). The file size does not change
       - every requested grid property at every grid-output time can be read by the
         extractor used downstream (post_sr3_to_npy.sr3_to_npy, same checks)
       - the well time series (TimeSeries/WELLS, SPECIAL HISTORY; used for energy,
         water and NPV) can be read
       - first and last grid-output date, number of grid-output times
       - optional md5, written as an md5 list that `md5sum -c` can check
     Reads over Z: can fail transiently, so a read error is retried before the file is
     reported as unreadable; copy_local_first copies it to local disk (md5-verified).
"""

import hashlib
import re
import tempfile
import time
from datetime import date
from pathlib import Path

import h5py

from post_sr3_to_npy import STATIC_PROPERTIES, copy_verified, sr3_to_npy

# ============================== .out files ==============================

NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
FIELD_HDR = re.compile(r'S T A R S\s+G R O U P\s+"FIELD"\s+S U M M A R Y')
NORMAL_STOP = re.compile(r"Stopping end time reached|Stopping (?:on|at) .*?(?:time|date)|"
                         r"\bnormal(?:ly)? terminat", re.I)     # \b so "Abnormal" doesn't match
FAILED = re.compile(r"Abnormal Termination|Terminating simulation|FATAL ERROR", re.I)
END_OF_RUN = re.compile(r"Date and Time of End of Run")
SIM_DATE = re.compile(r"DATE:\s*(\d{4}):([A-Za-z]{3}):(\d{1,2})")
MONTHS = {m: i for i, m in enumerate(
    ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"], 1)}
CASE_RE = re.compile(r"case(\d+)\.out", re.I)   # only case<N>.out files
ERR_COUNT = re.compile(r"(\d+)\s+Warning messages\.\s+(\d+)\s+Error messages\.")


def to_float(s):
    return float(s.replace("D", "E").replace("d", "e"))


def last_field_block(lines):
    """Return lines of the last FIELD group summary block."""
    idx = [i for i, l in enumerate(lines) if FIELD_HDR.search(l)]
    if not idx:
        return None
    start = idx[-1]
    # block ends at the next '====' closing line
    for j in range(start + 3, min(start + 200, len(lines))):
        if lines[j].lstrip().startswith("=====") and j > start + 20:
            return lines[start:j + 1]
    return lines[start:start + 120]


def total_col_value(line):
    """Last numeric token on a line = 'TOTAL FOR GROUP' column."""
    toks = re.findall(NUM, line.split("+", 1)[1] if "+" in line else line)
    return to_float(toks[-1]) if toks else None


def cum_from_block(block, basis="surface"):
    """Return (cum_inj, cum_prod) water from the FIELD block."""
    if basis == "surface":
        prod_hdr, inj_hdr = "surface cumulative production", "surface cumulative injection"
    else:
        prod_hdr, inj_hdr = "reservoir cumulative production", "reservoir cumulative injection"

    prod = inj = None
    section = None
    for l in block:
        # section headers start with exactly one space; data rows are indented more
        if re.match(r"^ \S", l):
            low = l.lower()
            section = "prod" if prod_hdr in low else "inj" if inj_hdr in low else None
            continue
        if section and re.match(r"^\s*Water\s", l):
            v = total_col_value(l)
            if section == "prod" and prod is None:
                prod = v
            elif section == "inj" and inj is None:
                inj = v
    return inj, prod


def sim_end_date(block):
    """Simulation date (YYYY-MM-DD) of the last FIELD summary = last time step written."""
    m = SIM_DATE.search(block[0]) if block else None
    if not m:
        return None
    y, mon, d = m.groups()
    mon = MONTHS.get(mon.upper())
    return f"{y}-{mon:02d}-{int(d):02d}" if mon else f"{y}:{m.group(2)}:{d}"


def analyze(path, basis="surface"):
    """
    Check one .out file. Returns (finished, mismatch_pct, end_date).

    finished: a normal stop message, the end-of-run banner, no error messages and no
    abnormal termination. end_date: date of the last FIELD summary (YYYY-MM-DD).
    """
    text = Path(path).read_text(errors="replace")
    lines = text.splitlines()

    normal_stop = bool(NORMAL_STOP.search(text))
    ended = bool(END_OF_RUN.search(text))
    errs = [int(m.group(2)) for m in ERR_COUNT.finditer(text)]
    has_errors = any(e > 0 for e in errs)
    failed = bool(FAILED.search(text))
    finished = normal_stop and ended and not has_errors and not failed

    mismatch = None
    block = last_field_block(lines)
    end_date = sim_end_date(block)
    if block:
        inj, prod = cum_from_block(block, basis)
        if inj and prod is not None:
            mismatch = abs(inj - prod) / abs(inj) * 100.0
    return finished, mismatch, end_date


def case_key(p):
    return int(CASE_RE.fullmatch(p.name).group(1))


def parse_cases(cases):
    """
    Normalise a case selection to a sorted list of 'case<N>' names, or None (= all cases).
    `cases` may be None, an iterable of ints / '<N>' / 'case<N>' strings (ranges included),
    or the path of a csv file with a 'case' column (e.g. a case list or a check summary).
    """
    if cases is None:
        return None
    if isinstance(cases, (str, Path)):
        import pandas as pd
        cases = pd.read_csv(cases)['case'].tolist()
    numbers = set()
    for c in cases:
        if isinstance(c, int) or str(c).strip().isdigit():
            numbers.add(int(c))
        else:
            m = re.fullmatch(r"case(\d+)", str(c).strip(), re.I)
            if not m:
                raise ValueError(f"Cannot interpret case selection entry {c!r} (use an int or 'case<N>')")
            numbers.add(int(m.group(1)))
    return [f"case{n}" for n in sorted(numbers)]


def parse_case_arg(text):
    """'1-600', '1,5,9-12', or a csv path -> selection accepted by parse_cases (None if text is None)."""
    if text is None:
        return None
    if text.lower().endswith('.csv'):
        return text
    numbers = []
    for part in text.split(','):
        part = part.strip()
        if '-' in part:
            a, b = part.split('-')
            numbers.extend(range(int(a), int(b) + 1))
        elif part:
            numbers.append(int(part))
    return numbers


def find_case_files(folder, recursive=False, cases=None):
    """
    case<N>.out files only, sorted numerically (other .out files are ignored).
    `cases` (see parse_cases) restricts the result to the selected cases; selected cases
    without a .out file are printed, so partially finished batches can be checked.
    """
    pattern = "**/*.out" if recursive else "*.out"
    files = [p for p in Path(folder).glob(pattern) if CASE_RE.fullmatch(p.name)]
    selected = parse_cases(cases)
    if selected is not None:
        files = [p for p in files if p.stem in set(selected)]
        missing = sorted(set(selected) - {p.stem for p in files}, key=lambda c: int(c[4:]))
        if missing:
            print(f"{len(missing)} selected cases have no .out file (not finished or not copied?): {missing}")
    return sorted(files, key=case_key)


def expected_cases(folder, cases=None):
    """
    Cases a batch should have results for: the selected `cases` (see parse_cases), or, with
    no selection, every case<N>.dat in the folder. Sorted 'case<N>' names. Used to report
    cases whose simulation wrote nothing (e.g. no CMG license: no .out and no sr3), which a
    search for case<N>.out alone cannot see.
    """
    selected = parse_cases(cases)
    if selected is not None:
        return selected
    return sorted((p.stem for p in Path(folder).glob('case*.dat') if p.stem[4:].isdigit()),
                  key=lambda c: int(c[4:]))


def check_out_files(folder, basis="surface", recursive=False, cases=None, show_progress=True):
    """
    Check every case<N>.out in a folder (or only the selected `cases`, see parse_cases).
    Returns a list of dicts with keys
    case, finished_normally ('y'/'n'), mismatch_pct (4 decimals or None), end_date.
    A file that cannot be parsed is reported as not finished.
    """
    files = find_case_files(folder, recursive, cases)
    if not files:
        raise FileNotFoundError(f"No case<N>.out files found in {Path(folder).resolve()}"
                                + (" for the selected cases" if cases is not None else ""))
    iterator = files
    if show_progress:
        from tqdm import tqdm
        iterator = tqdm(files, desc='checking .out')
    rows = []
    for p in iterator:
        try:
            ok, mm, end = analyze(p, basis)
        except Exception as e:
            print(f"{p.name}: failed ({e})")
            ok, mm, end = False, None, None
        rows.append({"case": p.stem, "finished_normally": "y" if ok else "n",
                     "mismatch_pct": None if mm is None else round(mm, 4),
                     "end_date": end})
    return rows


def flag_cases(rows, threshold, target_end=None):
    """Return flagged rows (with a 'reason' field) for cases that
    - did not finish normally,
    - have mismatch > threshold (or no mismatch value),
    - did not reach target_end (YYYY-MM-DD; None disables this check)."""
    target = date.fromisoformat(target_end) if target_end else None
    bad = []
    for r in rows:
        reasons = []
        mm = r["mismatch_pct"]
        if mm is not None and mm != mm:   # NaN (rows read back from a csv)
            mm = None
        if r["finished_normally"] == "n":
            reasons.append("not finished normally")
        if mm is None:
            reasons.append("no mismatch value")
        elif mm > threshold:
            reasons.append(f"mismatch {mm:.2f}% > {threshold}%")
        if target:
            try:
                reached = date.fromisoformat(r["end_date"])
            except (TypeError, ValueError):
                reached = None
            if reached is None or reached < target:
                reasons.append(f"end date {r['end_date'] if reached else 'NA'} < {target_end}")
        if reasons:
            bad.append({**r, "reason": "; ".join(reasons)})
    return bad


# ============================== sr3 files ==============================

MiB = 1 << 20
WELL_GROUPS = ('TimeSeries/WELLS', 'TimeSeries/SPECIAL HISTORY')


def sr3_date_to_iso(d):
    """sr3 dates are floats YYYYMMDD.fraction_of_day -> 'YYYY-MM-DD'."""
    d = int(d)
    return f"{d // 10000:04d}-{d // 100 % 100:02d}-{d % 100:02d}"


def scan_nul_blocks(path, compute_md5=False):
    """
    Read the file once; return (list of 1 MiB-aligned all-NUL block numbers, md5 or None).
    """
    zero = bytes(MiB)
    blocks, h = [], hashlib.md5() if compute_md5 else None
    with open(path, 'rb') as fh:
        n = 0
        while True:
            block = fh.read(MiB)
            if not block:
                break
            if h is not None:
                h.update(block)
            if len(block) == MiB and block == zero:
                blocks.append(n)
            n += 1
    return blocks, (h.hexdigest() if h is not None else None)


def _read_sr3_contents(path, property_list, expected_shape, expected_active, static_properties):
    """Grid properties via sr3_to_npy, then the well time series. Raises on any read error."""
    _, times = sr3_to_npy(path, property_list, expected_shape=expected_shape,
                          expected_active=expected_active, static_properties=static_properties)
    with h5py.File(path, 'r') as f:
        for g in WELL_GROUPS:
            try:
                f[f'{g}/Data'][()]
            except KeyError as e:
                raise KeyError(f"{g}/Data: {e}") from e
            except OSError as e:
                raise OSError(f"{g}/Data: {e}") from e
    return times


def check_sr3(
    sr3_path: str,
    property_list: list,
    expected_shape: tuple = None,
    expected_active: int = None,
    static_properties: tuple = STATIC_PROPERTIES,
    compute_md5: bool = False,
    copy_local_first: bool = False,
    local_work_dir: str = None,
    n_retries: int = 2,
    ):
    """
    Check one sr3 file. Returns a dict:
        file, exists, n_bytes, nul_mib_blocks ('' if none), md5 (if compute_md5),
        readable (grid properties and well data read without error), read_error,
        n_grid_times, first_grid_date, last_grid_date (YYYY-MM-DD), ok

    ok = exists, no NUL blocks and readable. A file with NUL blocks is not ok even if
    every requested dataset reads: the damage may sit in data not checked here.
    """
    sr3_path = Path(sr3_path)
    row = dict(file=sr3_path.name, exists=sr3_path.is_file(), n_bytes=None, nul_mib_blocks='',
               md5=None, readable=False, read_error='', n_grid_times=None,
               first_grid_date=None, last_grid_date=None, ok=False)
    if not row['exists']:
        row['read_error'] = 'file not found'
        return row
    row['n_bytes'] = sr3_path.stat().st_size
    blocks, row['md5'] = scan_nul_blocks(sr3_path, compute_md5)
    row['nul_mib_blocks'] = ' '.join(map(str, blocks))

    last_error = None
    for attempt in range(n_retries + 1):
        tmp_ctx = None
        try:
            path = sr3_path
            if copy_local_first:
                if local_work_dir is None:
                    tmp_ctx = tempfile.TemporaryDirectory()
                    work = Path(tmp_ctx.name)
                else:
                    work = Path(local_work_dir)
                    work.mkdir(parents=True, exist_ok=True)
                path = work / sr3_path.name
                copy_verified(sr3_path, path)
            times = _read_sr3_contents(path, property_list, expected_shape, expected_active,
                                       static_properties)
            row.update(readable=True, n_grid_times=len(times),
                       first_grid_date=sr3_date_to_iso(times[0][3]),
                       last_grid_date=sr3_date_to_iso(times[-1][3]))
            last_error = None
            break
        except (OSError, KeyError, RuntimeError) as e:
            # unreadable chunk or object header; may be transient over Z:, so retry
            last_error = e
            if attempt < n_retries:
                time.sleep(1)
        except ValueError as e:
            # wrong grid shape, active-cell count or non-finite values: not transient
            last_error = e
            break
        finally:
            if copy_local_first:
                if tmp_ctx is not None:
                    tmp_ctx.cleanup()
                else:
                    (Path(local_work_dir) / sr3_path.name).unlink(missing_ok=True)
    if last_error is not None:
        row['read_error'] = f"{type(last_error).__name__}: {str(last_error)[:200]}"
    row['ok'] = row['readable'] and not blocks
    return row


def check_sr3_files(sr3_folder_path, case_names, show_progress=True, **kwargs):
    """
    Run check_sr3 on <sr3_folder_path>/<case>.sr3 for each case name.
    kwargs are passed to check_sr3. Returns a list of dicts with a 'case' key first.
    """
    rows = []
    iterator = case_names
    if show_progress:
        from tqdm import tqdm
        iterator = tqdm(case_names, desc='checking sr3')
    for case in iterator:
        rows.append({'case': case, **check_sr3(Path(sr3_folder_path) / f'{case}.sr3', **kwargs)})
    return rows


def save_csv(df, path, update_existing=False, key='case'):
    """
    Save a DataFrame as csv. With update_existing, rows of an existing file at `path` are
    kept unless their `key` is in `df` (those are replaced), so a check of a subset of the
    cases updates the previous summary instead of overwriting it. Rows are sorted by case
    number. Returns the saved DataFrame.
    """
    import pandas as pd
    path = Path(path)
    n_kept = 0
    if update_existing and path.exists():
        old = pd.read_csv(path)
        old = old[~old[key].isin(df[key])]
        n_kept = len(old)
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', FutureWarning)   # all-NA columns in concat
            df = pd.concat([old, df], ignore_index=True)
    df = df.sort_values(key, key=lambda s: s.astype(str).str[4:].astype(int)).reset_index(drop=True)
    df.to_csv(path, index=False)
    if update_existing:
        print(f"Saved {path} ({len(df)} cases: {len(df) - n_kept} checked now, {n_kept} kept from the previous file)")
    else:
        print(f"Saved {path} ({len(df)} cases)")
    return df


SUMMARY_COLUMNS = ['case', 'use_case', 'reasons', 'finished_normally', 'mismatch_pct', 'end_date',
                   'n_grid_times', 'first_grid_date', 'last_grid_date', 'nul_mib_blocks', 'readable',
                   'read_error', 'n_bytes', 'md5', 'md5_matches_reference']


def _blank(v):
    """True for None, '' and NaN (an empty field of a csv read back with pandas)."""
    return v is None or (isinstance(v, str) and v == '') or (isinstance(v, float) and v != v)


def build_sim_check_summary(df_out, df_sr3, mismatch_threshold, target_end_date=None):
    """
    Combine the .out summary and the sr3 check (DataFrames, as saved by the notebook /
    runner, possibly read back from csv) into one row per case with
    use_case = 'y' only if the .out check passed (flag_cases), the sr3 exists, has no NUL
    blocks, is readable, its last grid output is not before target_end_date, and its md5
    matches the reference list (if compared). 'reasons' lists every problem; a case with an
    .out row but no sr3 row gets 'sr3 not checked'. Columns: SUMMARY_COLUMNS, sorted by case.
    """
    import pandas as pd
    df_out = df_out.copy()
    df_sr3 = df_sr3.copy()
    if 'md5_matches_reference' not in df_sr3.columns:
        df_sr3['md5_matches_reference'] = None
    out_reason = {r['case']: r['reason']
                  for r in flag_cases(df_out.to_dict('records'), mismatch_threshold, target_end_date)}
    target = date.fromisoformat(target_end_date) if target_end_date else None
    summary = df_out.merge(df_sr3, on='case', how='outer')
    reasons = []
    for _, r in summary.iterrows():
        why = []
        if _blank(r['finished_normally']):
            why.append('no .out file')
        elif r['case'] in out_reason:
            why.append(out_reason[r['case']])
        if r['exists'] != True:
            why.append('sr3 not checked' if _blank(r['exists']) else 'no sr3 file')
        else:
            if not _blank(r['nul_mib_blocks']):
                why.append(f"sr3 has NUL blocks ({r['nul_mib_blocks']})")
            if r['readable'] != True:
                why.append(f"sr3 unreadable ({r['read_error']})")
            elif target and date.fromisoformat(str(r['last_grid_date'])) < target:
                why.append(f"sr3 last grid output {r['last_grid_date']} < {target_end_date}")
            if r['md5_matches_reference'] is False or r['md5_matches_reference'] == False:
                why.append('sr3 md5 differs from reference')
        reasons.append('; '.join(why))
    summary['use_case'] = ['n' if w else 'y' for w in reasons]
    summary['reasons'] = reasons
    summary['n_grid_times'] = pd.to_numeric(summary['n_grid_times']).astype('Int64')  # gaps for unreadable files
    summary = summary[SUMMARY_COLUMNS]
    return summary.sort_values('case', key=lambda c: c.str[4:].astype(int)).reset_index(drop=True)


def write_md5_list(rows, path, update_existing=False):
    """
    Write 'md5  file' lines, the format of `md5sum` (check with `md5sum -c <path>`).
    With update_existing, entries of an existing list are kept unless the same file is in `rows`.
    """
    entries = read_md5_list(path) if (update_existing and Path(path).exists()) else {}
    for r in rows:
        if r.get('md5'):
            entries[r['file']] = r['md5']

    def num(name):
        m = re.search(r"\d+", name)
        return int(m.group()) if m else 0

    with open(path, 'w', newline='\n') as fh:
        for name in sorted(entries, key=num):
            fh.write(f"{entries[name]}  {name}\n")


def read_md5_list(path):
    """Read an md5sum-format list into {file name: md5}."""
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.strip():
            md5, name = line.split(None, 1)
            out[Path(name.strip().lstrip('*')).name] = md5.lower()
    return out
