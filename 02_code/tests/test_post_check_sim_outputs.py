"""Tests for post_check_sim_outputs.py (sr3 checks, md5 list, case selection, flags).

The .out parser was moved unchanged from the original notebook; it reproduces
sim_gen_000/0_out_summary.csv for all 200 cases (03_results/2026-10-13_post1_check_sim_outputs/).

Run from the repo root with:  python -m pytest 02_code/tests
"""
import hashlib
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import post_check_sim_outputs as chk  # noqa: E402
from test_post_sr3_to_npy import NI, NJ, NK, IPSTCS, make_sr3  # noqa: E402


def make_full_sr3(path, wells=True):
    make_sr3(path)
    if wells:
        with h5py.File(path, 'a') as f:
            for g in chk.WELL_GROUPS:
                f.create_dataset(f'{g}/Data', data=np.ones((2, 3, 2)), compression='gzip')
    return path


def test_check_sr3_ok(tmp_path):
    sr3 = make_full_sr3(tmp_path / 'case1.sr3')
    r = chk.check_sr3(sr3, ['PRES', 'TEMP', 'PERMI'], expected_shape=(NI, NJ, NK),
                      expected_active=IPSTCS.size, compute_md5=True)
    assert r['ok'] and r['readable'] and r['nul_mib_blocks'] == '' and r['read_error'] == ''
    assert r['n_grid_times'] == 2 and r['first_grid_date'] == '2030-01-01' and r['last_grid_date'] == '2030-01-06'
    assert r['md5'] == hashlib.md5(sr3.read_bytes()).hexdigest()


def test_check_sr3_damaged_chunk_and_missing_well_data(tmp_path):
    sr3 = make_full_sr3(tmp_path / 'case1.sr3')
    with h5py.File(sr3, 'r') as f:
        ch = f['SpatialProperties/000005/PRES'].id.get_chunk_info(0)
    data = bytearray(sr3.read_bytes())
    data[ch.byte_offset:ch.byte_offset + ch.size] = bytes(ch.size)
    sr3.write_bytes(bytes(data))
    r = chk.check_sr3(sr3, ['PRES'], n_retries=0)
    assert not r['ok'] and not r['readable'] and 'OSError' in r['read_error']

    no_wells = make_full_sr3(tmp_path / 'case2.sr3', wells=False)
    r = chk.check_sr3(no_wells, ['PRES'], n_retries=0)
    assert not r['ok'] and 'TimeSeries' in r['read_error']

    r = chk.check_sr3(tmp_path / 'case3.sr3', ['PRES'])
    assert not r['exists'] and not r['ok'] and r['read_error'] == 'file not found'


def test_check_sr3_local_copy(tmp_path):
    sr3 = make_full_sr3(tmp_path / 'case1.sr3')
    work = tmp_path / 'work'
    r = chk.check_sr3(sr3, ['PRES'], copy_local_first=True, local_work_dir=work)
    assert r['ok'] and not list(work.iterdir())  # local copy removed


def test_scan_nul_blocks(tmp_path):
    f = tmp_path / 'x.bin'
    data = bytearray(np.random.default_rng(0).integers(1, 255, 3 * chk.MiB + 100, dtype=np.uint8).tobytes())
    data[chk.MiB:2 * chk.MiB] = bytes(chk.MiB)           # aligned NUL block -> reported
    data[2 * chk.MiB + 10:2 * chk.MiB + 5000] = bytes(4990)  # short NUL run -> not reported
    f.write_bytes(bytes(data))
    blocks, md5 = chk.scan_nul_blocks(f, compute_md5=True)
    assert blocks == [1] and md5 == hashlib.md5(bytes(data)).hexdigest()


def test_md5_list_round_trip(tmp_path):
    rows = [{'file': 'case1.sr3', 'md5': 'ab' * 16}, {'file': 'case2.sr3', 'md5': None}]
    p = tmp_path / 'md5_list.txt'
    chk.write_md5_list(rows, p)
    assert p.read_bytes() == f"{'ab' * 16}  case1.sr3\n".encode()
    # md5sum binary-mode marker '*' and paths are accepted
    p.write_text(f"{'CD' * 16} *sub/case2.sr3\n")
    assert chk.read_md5_list(p) == {'case2.sr3': 'cd' * 16}


def test_case_files_and_flags(tmp_path):
    for name in ['case2.out', 'case10.out', 'case1.out', 'base.out', 'case1_old.out']:
        (tmp_path / name).write_text('')
    assert [p.name for p in chk.find_case_files(tmp_path)] == ['case1.out', 'case2.out', 'case10.out']
    rows = [{'case': 'case1', 'finished_normally': 'y', 'mismatch_pct': 0.1, 'end_date': '2060-01-01'},
            {'case': 'case2', 'finished_normally': 'n', 'mismatch_pct': 7.0, 'end_date': '2050-01-01'},
            {'case': 'case3', 'finished_normally': 'y', 'mismatch_pct': None, 'end_date': None}]
    bad = {b['case']: b['reason'] for b in chk.flag_cases(rows, 5, '2060-01-01')}
    assert set(bad) == {'case2', 'case3'}
    assert bad['case2'] == 'not finished normally; mismatch 7.00% > 5%; end date 2050-01-01 < 2060-01-01'
    assert bad['case3'] == 'no mismatch value; end date NA < 2060-01-01'


def test_parse_cases_and_selection(tmp_path, capsys):
    assert chk.parse_cases(None) is None
    assert chk.parse_cases([3, 'case1', '2', 10]) == ['case1', 'case2', 'case3', 'case10']
    assert chk.parse_cases(range(1, 4)) == ['case1', 'case2', 'case3']
    csv = tmp_path / 'list.csv'
    csv.write_text('case,x\ncase5,1\ncase2,2\n')
    assert chk.parse_cases(csv) == ['case2', 'case5']
    with pytest.raises(ValueError):
        chk.parse_cases(['base'])
    for name in ['case1.out', 'case2.out', 'case3.out', 'base.out']:
        (tmp_path / name).write_text('')
    found = chk.find_case_files(tmp_path, cases=[1, 3, 7])
    assert [p.name for p in found] == ['case1.out', 'case3.out']
    assert 'case7' in capsys.readouterr().out          # selected but missing: reported
    assert [p.name for p in chk.find_case_files(tmp_path)] == ['case1.out', 'case2.out', 'case3.out']
    with pytest.raises(FileNotFoundError):
        chk.check_out_files(tmp_path, cases=[9])


def test_save_csv_update_existing(tmp_path):
    import pandas as pd
    path = tmp_path / 's.csv'
    first = pd.DataFrame({'case': ['case1', 'case2'], 'v': [1, 2]})
    chk.save_csv(first, path)
    second = pd.DataFrame({'case': ['case10', 'case2'], 'v': [10, 22]})
    merged = chk.save_csv(second, path, update_existing=True)
    assert merged['case'].tolist() == ['case1', 'case2', 'case10']     # numeric case order
    assert merged['v'].tolist() == [1, 22, 10]                          # case2 replaced, case1 kept
    overwritten = chk.save_csv(second, path, update_existing=False)
    assert overwritten['case'].tolist() == ['case2', 'case10']
    assert pd.read_csv(path)['case'].tolist() == ['case2', 'case10']


def test_write_md5_list_update_existing(tmp_path):
    path = tmp_path / 'md5.txt'
    chk.write_md5_list([{'file': 'case1.sr3', 'md5': 'a' * 32}, {'file': 'case3.sr3', 'md5': 'b' * 32}], path)
    chk.write_md5_list([{'file': 'case2.sr3', 'md5': 'c' * 32}, {'file': 'case3.sr3', 'md5': 'd' * 32}],
                       path, update_existing=True)
    assert chk.read_md5_list(path) == {'case1.sr3': 'a' * 32, 'case2.sr3': 'c' * 32, 'case3.sr3': 'd' * 32}
    assert [l.split()[1] for l in path.read_text().splitlines()] == ['case1.sr3', 'case2.sr3', 'case3.sr3']
    chk.write_md5_list([{'file': 'case2.sr3', 'md5': 'e' * 32}], path)      # overwrite
    assert chk.read_md5_list(path) == {'case2.sr3': 'e' * 32}


def test_build_sim_check_summary(tmp_path):
    import pandas as pd
    df_out = pd.DataFrame([
        {'case': 'case1', 'finished_normally': 'y', 'mismatch_pct': 0.1, 'end_date': '2060-01-01'},
        {'case': 'case2', 'finished_normally': 'n', 'mismatch_pct': 7.0, 'end_date': '2050-01-01'},
        {'case': 'case3', 'finished_normally': 'y', 'mismatch_pct': 0.2, 'end_date': '2060-01-01'},
        {'case': 'case10', 'finished_normally': 'y', 'mismatch_pct': 0.2, 'end_date': '2060-01-01'},
        {'case': 'case5', 'finished_normally': 'y', 'mismatch_pct': 0.2, 'end_date': '2060-01-01'}])
    sr3 = lambda case, **kw: {**dict(case=case, file=f'{case}.sr3', exists=True, n_bytes=10, nul_mib_blocks='',
                               md5='m', readable=True, read_error='', n_grid_times=2, first_grid_date='2030-01-01',
                               last_grid_date='2060-01-01', ok=True, md5_matches_reference=None), **kw}
    df_sr3 = pd.DataFrame([
        sr3('case1'),
        sr3('case2'),
        sr3('case3', nul_mib_blocks='4 5', ok=False),
        sr3('case4'),                                                       # sr3 without .out
        sr3('case5', readable=False, read_error='KeyError: x', n_grid_times=None, last_grid_date=None, ok=False),
        sr3('case10', last_grid_date='2055-01-01', md5_matches_reference=False)])
    # round trip through csv, as in the notebook's Step 4 and the runner
    df_out.to_csv(tmp_path / 'o.csv', index=False); df_sr3.to_csv(tmp_path / 's.csv', index=False)
    summary = chk.build_sim_check_summary(pd.read_csv(tmp_path / 'o.csv'), pd.read_csv(tmp_path / 's.csv'), 5, '2060-01-01')
    assert list(summary.columns) == chk.SUMMARY_COLUMNS
    assert summary['case'].tolist() == ['case1', 'case2', 'case3', 'case4', 'case5', 'case10']
    r = summary.set_index('case')
    assert r.loc['case1', 'use_case'] == 'y' and r.loc['case1', 'reasons'] == ''
    assert r.loc['case2', 'reasons'] == 'not finished normally; mismatch 7.00% > 5%; end date 2050-01-01 < 2060-01-01'
    assert r.loc['case3', 'reasons'] == 'sr3 has NUL blocks (4 5)'
    assert r.loc['case4', 'reasons'] == 'no .out file'
    assert r.loc['case5', 'reasons'] == 'sr3 unreadable (KeyError: x)'
    assert r.loc['case10', 'reasons'] == 'sr3 last grid output 2055-01-01 < 2060-01-01; sr3 md5 differs from reference'
    assert (summary['use_case'] == 'y').sum() == 1
    assert str(summary['n_grid_times'].dtype) == 'Int64' and pd.isna(r.loc['case5', 'n_grid_times'])
    # .out checked, sr3 not checked
    s2 = chk.build_sim_check_summary(df_out.iloc[:1], df_sr3.iloc[1:2], 5, None)
    assert s2.set_index('case').loc['case1', 'reasons'] == 'sr3 not checked'
    assert s2.set_index('case').loc['case2', 'reasons'] == 'no .out file'


def test_parse_case_arg():
    parse_case_arg = chk.parse_case_arg
    assert parse_case_arg(None) is None
    assert parse_case_arg('1-3') == [1, 2, 3]
    assert parse_case_arg('1,5,9-11') == [1, 5, 9, 10, 11]
    assert parse_case_arg('list.csv') == 'list.csv'


def test_expected_cases(tmp_path):
    for name in ['case2.dat', 'case10.dat', 'case1.dat', 'base.dat', 'case1_old.dat']:
        (tmp_path / name).write_text('')
    assert chk.expected_cases(tmp_path) == ['case1', 'case2', 'case10']
    assert chk.expected_cases(tmp_path, [4, 2]) == ['case2', 'case4']   # selection wins


def test_runner_reports_case_without_output(tmp_path, capsys):
    """A case with only case<N>.dat (task got no CMG license) is listed and gets use_case 'n'."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
    import pandas as pd
    import sherlock_post_check_out_sr3_files as runner
    for n in (1, 2, 3):
        (tmp_path / f'case{n}.dat').write_text('')
    for n in (1, 2):
        (tmp_path / f'case{n}.out').write_text('')
        make_full_sr3(tmp_path / f'case{n}.sr3')
    runner.main([str(tmp_path), '--prefix', 't', '--no-progress', '--properties', 'PRES,TEMP',
                 '--expected-shape', f'{NI},{NJ},{NK}', '--expected-active', str(IPSTCS.size),
                 '--target-end-date', ''])
    out = capsys.readouterr().out
    assert "1 cases without a .out or sr3 file" in out and 'sbatch --array=3 0_submit_parallel_command.sbatch' in out
    s = pd.read_csv(tmp_path / '0_t_sim_check_summary.csv').set_index('case')
    assert list(s.index) == ['case1', 'case2', 'case3']
    assert s.loc['case3', 'use_case'] == 'n' and s.loc['case3', 'reasons'] == 'no .out file; no sr3 file'
