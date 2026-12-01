"""Tests for local_stars_array.py (the Slurm-array-like local STARS scheduler).

A fake simulator (a small Python script) stands in for st202420.exe: it writes case<N>.out,
case<N>.sr3 and case<N>.geo next to the dat file, prints the end-of-run lines STARS prints,
and can be told through the dat file to fail, sleep or stop without 'Normal Termination'.

Run from the repo root with:  python -m pytest 02_code/tests/test_local_stars_array.py
"""
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import local_stars_array as lsa  # noqa: E402

FAKE_STARS = r'''
import sys, time, pathlib
args = sys.argv[1:]
dat = pathlib.Path(args[args.index('-f') + 1])
text = dat.read_text()
stem = dat.stem
if 'SLEEP' in text:
    time.sleep(float(text.split('SLEEP')[1].split()[0]))
for inc in [l.split("'")[1] for l in text.splitlines() if l.strip().lower().startswith('*include')]:
    assert (dat.parent / inc).exists(), inc
(dat.parent / f'{stem}.out').write_text('out of ' + stem + '\n' + text)
(dat.parent / f'{stem}.sr3').write_bytes(bytes(range(256)) * 10)
(dat.parent / f'{stem}.geo').write_bytes(b'geo' * 100)
print('  Timesteps:     66  Newton Cycles:       84  Cuts:      0')
if 'CRASH' in text:
    print('  Simulation stopped: fake error'); sys.exit(3)
if 'NOTERM' in text:
    sys.exit(0)
if 'WINDOWS' in text:   # the Windows build prints no Normal Termination line
    print('          Stopping end time reached      time =  10957.00000 days    1 Jan 2060')
    print('          Elapsed Time to End of Run:     0 hr, 24 min, 17 sec'); sys.exit(0)
print('  End of Simulation: Normal Termination')
'''


@pytest.fixture
def batch(tmp_path):
    """A batch folder with 4 cases and include files, like <prefix>_dat_files on Z:."""
    root = tmp_path / 'oak'
    (root / 'data_gridfiles').mkdir(parents=True)
    (root / 'data_properties').mkdir()
    (root / 'data_gridfiles' / 'corners.dat').write_bytes(b'c' * 5000)
    (root / 'data_properties' / 'R1_PORO.dat').write_bytes(b'p' * 3000)
    (root / 'data_properties' / 'R2_PORO.dat').write_bytes(b'q' * 3000)
    b = root / 'test_dat_files'
    b.mkdir()
    for n, real in zip(range(1, 5), ['R1', 'R2', 'R1', 'R2']):
        (b / f'case{n}.dat').write_text(f"*TITLE1 'case{n}'\n*include '../data_gridfiles/corners.dat'\n"
                                        f"*INCLUDE '../data_properties/{real}_PORO.dat'\nSTOP\n")
    fake = tmp_path / 'fake_stars.py'
    fake.write_text(FAKE_STARS)
    return b, [sys.executable, '-I', str(fake)], tmp_path / 'work'


def make_job(batch, **kw):
    b, exe, work = batch
    opts = dict(work_root=work, exe=exe, threads=2, throttle=2, time_limit_s=30, poll_s=0.2, log=lambda m: None)
    opts.update(kw)
    return LocalStarsArrayForTest(b, **opts)


class LocalStarsArrayForTest(lsa.LocalStarsArray):
    pass


# ----------------------------------------------------------------------------- parsing
def test_parse_array():
    assert lsa.parse_array('1-5') == ([1, 2, 3, 4, 5], None)
    assert lsa.parse_array('1,5,9-12%4') == ([1, 5, 9, 10, 11, 12], 4)
    assert lsa.parse_array('%8', [3, 1, 2]) == ([1, 2, 3], 8)
    assert lsa.parse_array('', [2]) == ([2], None)
    with pytest.raises(ValueError):
        lsa.parse_array('5-1')
    with pytest.raises(ValueError):
        lsa.parse_array('')


def test_parse_time_limit():
    assert lsa.parse_time_limit('1:00:00') == 3600
    assert lsa.parse_time_limit('45:00') == 2700
    assert lsa.parse_time_limit('90') == 5400
    assert lsa.parse_time_limit('1-12:00:00') == 86400 + 12 * 3600


def test_compress_ranges():
    assert lsa.compress_ranges([1, 2, 3, 7, 9, 10]) == '1-3,7,9-10'
    assert lsa.compress_ranges([]) == ''
    assert lsa.compress_ranges([4]) == '4'


def test_includes_and_cases(batch):
    b, _, _ = batch
    assert lsa.includes_of(b / 'case1.dat') == ['../data_gridfiles/corners.dat', '../data_properties/R1_PORO.dat']
    assert lsa.cases_in_folder(b) == [1, 2, 3, 4]


def test_copy_verified_detects_damage(tmp_path, monkeypatch):
    src = tmp_path / 'a.bin'
    src.write_bytes(b'x' * 4096)
    dst = tmp_path / 'b.bin'
    real_copy = lsa.shutil.copyfile
    calls = []

    def bad_copy(s, d):   # first copy damaged (NUL block), second fine
        real_copy(s, d)
        calls.append(1)
        if len(calls) == 1:
            with open(d, 'r+b') as f:
                f.seek(1024)
                f.write(b'\0' * 1024)
    monkeypatch.setattr(lsa.shutil, 'copyfile', bad_copy)
    assert lsa.copy_verified(src, dst, n_tries=3, pause_s=0) == lsa.md5(src)
    assert len(calls) == 2 and dst.read_bytes() == src.read_bytes()
    assert not (tmp_path / 'b.bin.part').exists()


# ----------------------------------------------------------------------------- the array
def test_run_array_copies_back_and_throttles(batch):
    b, exe, work = batch
    for n in (1, 2, 3, 4):
        text = (b / f'case{n}.dat').read_text()
        (b / f'case{n}.dat').write_text(text.replace('STOP', 'SLEEP 1.0\nSTOP'))
    (b / 'case3.dat').write_text((b / 'case3.dat').read_text().replace('STOP', 'WINDOWS\nSTOP'))
    job = make_job(batch, throttle=2, job_id='J1')
    t0 = time.time()
    results = job.run([1, 2, 3, 4])
    elapsed = time.time() - t0
    assert results == {'done': [1, 2, 3, 4]} or sorted(results['done']) == [1, 2, 3, 4]
    assert elapsed >= 2.0, 'two rounds of 2 cases'
    for n in (1, 2, 3, 4):
        assert (b / f'case{n}.out').exists() and (b / f'case{n}.sr3').exists() and (b / f'case{n}.geo').exists()
        tail = (b / f'local-J1_{n}.out').read_text().rstrip()
        assert tail.endswith('Normal Termination') or 'Stopping end time reached' in tail
        assert not (job.work / f'case{n}.sr3').exists(), 'local copy removed after a verified copy back'
    assert (job.work.parent / 'data_gridfiles' / 'corners.dat').exists(), '../data_gridfiles resolves next to the batch'
    assert lsa.md5(job.work.parent / 'data_properties' / 'R2_PORO.dat') == lsa.md5(b.parent / 'data_properties' / 'R2_PORO.dat')
    state = job.read_state()
    assert all(state[n]['status'] == 'done' and state[n]['normal_termination'] == 'True' for n in (1, 2, 3, 4))
    assert state[1]['timesteps'] == '66'


def test_log_summary_windows_and_linux(tmp_path):
    lin = tmp_path / 'lin.out'
    lin.write_text('  Timesteps:     65  Newton Cycles: 84\n  End of Simulation: Normal Termination\n')
    win = tmp_path / 'win.out'
    win.write_text('          Stopping end time reached      time =     90.00000 days    1 Apr 2030\n'
                   '          Elapsed Time to End of Run:     0 hr, 12 min, 12 sec\n')
    bad = tmp_path / 'bad.out'
    bad.write_text('  Simulation stopped: fake error\n')
    assert lsa.log_summary(lin) == (True, 65)
    assert lsa.log_summary(win) == (True, None)
    assert lsa.log_summary(bad) == (False, None)


def test_failed_no_termination_timeout_and_skip(batch):
    b, exe, work = batch
    (b / 'case2.dat').write_text((b / 'case2.dat').read_text().replace('STOP', 'CRASH\nSTOP'))
    (b / 'case3.dat').write_text((b / 'case3.dat').read_text().replace('STOP', 'NOTERM\nSTOP'))
    (b / 'case4.dat').write_text((b / 'case4.dat').read_text().replace('STOP', 'SLEEP 30\nSTOP'))
    job = make_job(batch, throttle=4, time_limit_s=2, job_id='J2')
    results = job.run([1, 2, 3, 4, 9])
    assert results['done'] == [1]
    assert sorted(results['failed']) == [2, 3, 9]
    assert results['timeout'] == [4]
    assert (b / 'case2.out').exists(), 'outputs of a failed run are copied back for the post1 check'
    state = job.read_state()
    assert state[2]['exit_code'] == '3' and state[3]['normal_termination'] == 'False'
    assert state[4]['status'] == 'timeout' and state[9]['note'] == 'no dat file'
    # resubmission skips the finished case (not the failed one, although its .out was copied back) unless forced
    (b / 'case2.dat').write_text((b / 'case2.dat').read_text().replace('CRASH\n', ''))
    job2 = make_job(batch, throttle=2, job_id='J3')
    assert job2.plan([1, 2]) == ([2], [1], [])
    results = job2.run([1, 2])
    assert results['done'] == [2] and results['skipped'] == [1]
    job3 = make_job(batch, force=True, job_id='J4')
    assert job3.plan([1, 2]) == ([1, 2], [], [])


def test_stop_file_drains_queue(batch):
    b, exe, work = batch
    for n in (1, 2, 3, 4):
        (b / f'case{n}.dat').write_text((b / f'case{n}.dat').read_text().replace('STOP', 'SLEEP 1.5\nSTOP'))
    job = make_job(batch, throttle=1, job_id='J5')
    job.work.mkdir(parents=True, exist_ok=True)
    threading.Timer(0.5, lambda: job.stop_file.write_text('')).start()
    results = job.run([1, 2, 3, 4])
    assert results['done'] == [1]
    assert sorted(results['skipped']) == [2, 3, 4]
    assert not (b / 'case2.out').exists()


def test_missing_include_is_a_staging_failure(batch):
    b, exe, work = batch
    (b / 'case1.dat').write_text("*include '../data_gridfiles/nothere.dat'\nSTOP\n")
    job = make_job(batch, job_id='J6')
    results = job.run([1])
    assert results == {'failed': [1]}
    assert 'staging' in job.read_state()[1]['note']


def test_notebook_helpers_build_launch_summarize(batch, tmp_path):
    b, exe, work = batch
    python, flag, fake = exe
    cmd = lsa.build_command(b, '1-2%2', threads=1, time_limit='5:00', work_root=work, copy_geo=False,
                            job_id='JN', exe=f'{flag} {fake}', python=python)
    assert cmd[:2] == [python, str(lsa.SCRIPT_PATH)] and '--no-geo' in cmd and cmd[cmd.index('--job-id') + 1] == 'JN'
    # the script cannot take a multi-word exe, so launch the fake through the class instead and test launch_detached
    # with a plain python command that exits after writing a marker
    marker = tmp_path / 'marker.txt'
    pid = lsa.launch_detached([python, '-c', f"open(r'{marker}', 'w').write('hi')"], tmp_path / 'console.log')
    for _ in range(100):
        if marker.exists() and not lsa.pid_running(pid):
            break
        time.sleep(0.1)
    assert marker.read_text() == 'hi'
    assert not lsa.pid_running(pid)
    # state summary / progress report on a finished job
    job = make_job(batch, throttle=2, job_id='JS')
    job.run([1, 2, 3])
    last, counts = lsa.summarize_state(job.state_path, job_id='JS')
    assert counts == {'done': 3} and last['case'].tolist() == [1, 2, 3]
    report = lsa.progress_report(job.state_path, job_id='JS', throttle=2)
    assert report.startswith('status: done 3') and 'mean run time' in report
    assert lsa.summarize_state(job.state_path, job_id='nothing')[1] == {}
    assert lsa.progress_report(tmp_path / 'absent.csv') == 'no state yet'


def test_launch_detached_keeps_percent_and_spaces(tmp_path):
    """The .cmd launcher (Windows) must pass '1-3%3' and arguments with spaces unchanged."""
    out = tmp_path / 'argv.txt'
    code = f"import sys; open(r'{out}', 'w').write('|'.join(sys.argv[1:]))"
    pid = lsa.launch_detached([sys.executable, '-c', code, '--array', '1-3%3', 'a b', '100%'], tmp_path / 'c.log')
    for _ in range(100):
        if out.exists() and not lsa.pid_running(pid):
            break
        time.sleep(0.1)
    assert out.read_text() == '--array|1-3%3|a b|100%'


def test_alive_jobs_and_script_guard(batch, tmp_path):
    b, exe, work = batch
    python = exe[0]
    wf = work / b.name
    wf.mkdir(parents=True)
    (wf / '0_local_array_DEAD.pid').write_text('999999')
    (wf / '0_local_array_JUNK.pid').write_text('not a pid')
    assert lsa.alive_jobs(wf) == []
    sleeper = subprocess.Popen([python, '-c', 'import time; time.sleep(20)'])
    try:
        (wf / '0_local_array_LIVE.pid').write_text(str(sleeper.pid))
        assert lsa.alive_jobs(wf) == [('LIVE', sleeper.pid)]
        # the script refuses a second submission on the batch (exit code 2 from argparse error) ...
        r = subprocess.run([python, str(lsa.SCRIPT_PATH), str(b), '--array', '1%1', '--work-dir', str(work),
                            '--exe', python, '--time', '1:00'], capture_output=True, text=True)
        assert r.returncode == 2 and 'already running on this batch: job LIVE' in r.stderr
        assert not (b / 'case1.out').exists()
    finally:
        sleeper.kill()
        sleeper.wait()
    # ... and runs once the other job is gone (a plain python as 'STARS' fails the case, which is fine here)
    r = subprocess.run([python, str(lsa.SCRIPT_PATH), str(b), '--array', '1%1', '--work-dir', str(work),
                        '--exe', python, '--time', '1:00', '--job-id', 'G2'], capture_output=True, text=True)
    assert 'job G2' in r.stdout and not (wf / '0_local_array_G2.pid').exists(), 'pid file removed at the end'
