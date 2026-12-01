"""
A Slurm-array-like scheduler for CMG STARS on a Windows workstation (SE3-TS2).

Reproduces what `0_submit_parallel_command.sbatch --array=1-N%K` does on Sherlock:
the cases of a batch folder are queued, at most K run at once, and a new case starts
as soon as any case finishes, until the array is done. Each case runs

    st<version>.exe -f case<N>.dat -parasol <threads> -doms

Differences to Sherlock, all because of the Z: (Oak SMB) mount:
- The batch folder on Z: is read only. Each case is staged to a local work folder
  (default ~/local_stars_runs/<batch name>/) with its include files mirrored next to it
  (../data_gridfiles, ../data_properties), every copy verified by md5, and STARS runs
  there. Writing 60-150 MB sr3/geo files directly over Z: risks the 1 MiB NUL blocks
  recorded in 00_project/FACTS.md.
- After a case ends, case<N>.out, case<N>.sr3, case<N>.geo (unless copy_geo=False) and the
  console log local-<jobid>_<N>.out (the equivalent of slurm-<jobid>_<N>.out) are copied back
  to the batch folder, each verified by md5 read back from Z:.
- Cases that already have case<N>.out and case<N>.sr3 in the batch folder are skipped unless
  force=True, so resubmitting a range after a partial run only runs what is missing.
- A per-case wall-time limit (default 1:00:00 like gen014) kills the STARS process; the case
  is recorded as 'timeout' and listed for resubmission, like a Slurm TIMEOUT.
- Create a file named STOP in the work folder of the batch to let the running cases finish
  and start no new ones (like scancel on the pending tasks). Ctrl+C kills the running cases.

State: <work>/<batch>/0_local_array_state.csv (one row per case and attempt: status queued /
running / done / failed / timeout / copy_failed / skipped, start, end, elapsed_s, exit code,
normal_termination, job id). The status of a case is its last row.

Use from the command line through 02_code/scripts/local_submit_stars_array.py.
"""
from __future__ import annotations

import csv
import hashlib
import os
import re
import shutil
import socket
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

INCLUDE_RE = re.compile(r"""^\s*\*?include\s+['"]([^'"]+)['"]""", re.I)
STATE_FIELDS = ['case', 'status', 'job_id', 'start', 'end', 'elapsed_s', 'exit_code',
                'normal_termination', 'timesteps', 'threads', 'host', 'note']
DEFAULT_EXE = Path(os.environ.get('CMG_HOME', r'C:\Program Files\CMG')) / 'STARS' / '2024.20' / 'Win_x64' / 'EXE' / 'st202420.exe'
OUTPUT_SUFFIXES = ('.out', '.sr3', '.geo')


# ----------------------------------------------------------------------------- small helpers
def md5(path, chunk=8 * 1024 * 1024):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(chunk), b''):
            h.update(block)
    return h.hexdigest()


def copy_verified(src, dst, n_tries=3, pause_s=5.0):
    """
    Copy src to dst (through dst + '.part', then rename) and check that the copy read back
    has the md5 of the source. Retries n_tries times with a pause: transient Z: read errors
    and NUL-block copies are both caught by the md5 (00_project/FACTS.md).
    """
    src, dst = Path(src), Path(dst)
    tmp = dst.with_name(dst.name + '.part')
    last = None
    for attempt in range(1, n_tries + 1):
        try:
            source_md5 = md5(src)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, tmp)
            if md5(tmp) == source_md5:
                os.replace(tmp, dst)
                return source_md5
            last = IOError(f'{src.name}: copy does not match the source (attempt {attempt}/{n_tries})')
        except OSError as e:
            last = e
        if attempt < n_tries:
            time.sleep(pause_s)
    if tmp.exists():
        tmp.unlink()
    raise IOError(f'{src} -> {dst}: {last}')


def parse_array(text, n_cases_in_folder=None):
    """
    Slurm --array syntax -> (sorted list of case numbers, throttle or None).
    '1-600', '1,5,9-12', '1-4800%10', '%8' (= all cases in the folder, 8 at a time).
    """
    throttle = None
    text = (text or '').strip()
    if '%' in text:
        text, k = text.split('%', 1)
        throttle = int(k)
    numbers = set()
    if text.strip() == '':
        if n_cases_in_folder is None:
            raise ValueError('an empty array needs the number of cases in the folder')
        numbers = set(n_cases_in_folder)
    for part in text.split(','):
        part = part.strip()
        if not part:
            continue
        if '-' in part:
            a, b = part.split('-')
            if int(b) < int(a):
                raise ValueError(f'bad range {part!r}')
            numbers.update(range(int(a), int(b) + 1))
        else:
            numbers.add(int(part))
    return sorted(numbers), throttle


def parse_time_limit(text):
    """Slurm time syntax -> seconds: '90' (minutes), '45:00' (minutes:seconds), '1:00:00', '1-12:00:00' (days-h:m:s)."""
    text = str(text).strip()
    days = 0
    if '-' in text:
        d, text = text.split('-', 1)
        days = int(d)
    parts = [int(p) for p in text.split(':')]
    if len(parts) == 1:
        seconds = parts[0] * 60
    elif len(parts) == 2:
        seconds = parts[0] * 60 + parts[1]
    elif len(parts) == 3:
        seconds = parts[0] * 3600 + parts[1] * 60 + parts[2]
    else:
        raise ValueError(f'bad time limit {text!r}')
    return days * 86400 + seconds


def cases_in_folder(folder):
    """Case numbers of the case<N>.dat files in a folder."""
    out = []
    for p in Path(folder).glob('case*.dat'):
        m = re.fullmatch(r'case(\d+)\.dat', p.name, re.I)
        if m:
            out.append(int(m.group(1)))
    return sorted(out)


def includes_of(dat_path):
    """The include paths of a dat file as written (relative to the dat file's folder)."""
    found = []
    with open(dat_path, 'r', encoding='latin-1') as f:
        for line in f:
            m = INCLUDE_RE.match(line)
            if m:
                found.append(m.group(1))
    return found


def compress_ranges(numbers):
    """[1,2,3,7,9,10] -> '1-3,7,9-10' (for the resubmit command)."""
    numbers = sorted(set(numbers))
    if not numbers:
        return ''
    parts, start, prev = [], numbers[0], numbers[0]
    for n in numbers[1:] + [None]:
        if n is not None and n == prev + 1:
            prev = n
            continue
        parts.append(f'{start}-{prev}' if start != prev else f'{start}')
        if n is not None:
            start = prev = n
    return ','.join(parts)


def outputs_present(folder, n, need=('.out', '.sr3')):
    return all((Path(folder) / f'case{n}{s}').exists() for s in need)


def log_summary(log_path):
    """
    (normal_termination, timesteps) from a STARS console log.

    The Linux build (Sherlock, slurm-<job>_<N>.out) ends with a statistics block
    ('Timesteps: ...', 'End of Simulation: Normal Termination'). The Windows build (2024.20)
    prints neither; its normal end is 'Stopping end time reached   time = ... days' followed by
    'Elapsed Time to End of Run'. Both are accepted; timesteps is None when not printed.
    """
    normal, steps = False, None
    try:
        with open(log_path, 'r', encoding='latin-1', errors='replace') as f:
            for line in f:
                if 'Normal Termination' in line or 'Stopping end time reached' in line:
                    normal = True
                m = re.search(r'Timesteps:\s*(\d+)', line)
                if m:
                    steps = int(m.group(1))
    except OSError:
        pass
    return normal, steps


# ----------------------------------------------------------------------------- the scheduler
class LocalStarsArray:
    """
    Run the cases of one batch folder like a throttled Slurm array. See the module docstring.

    exe may be a path (STARS) or a list (command prefix, used by the tests to substitute
    a fake simulator); the case arguments `-f case<N>.dat -parasol <threads> -doms` are appended.
    """

    def __init__(self, batch_folder, work_root=None, exe=DEFAULT_EXE, threads=8, throttle=8,
                 time_limit_s=3600, copy_geo=True, force=False, poll_s=5.0, extra_args=(),
                 job_id=None, log=print):
        self.batch = Path(batch_folder).resolve()
        if not self.batch.is_dir():
            raise FileNotFoundError(self.batch)
        self.name = self.batch.name
        self.work_root = Path(work_root) if work_root else Path.home() / 'local_stars_runs'
        self.work = self.work_root / self.name
        self.exe = list(exe) if isinstance(exe, (list, tuple)) else [str(exe)]
        self.threads = int(threads)
        self.throttle = max(1, int(throttle))
        self.time_limit_s = time_limit_s
        self.copy_geo = copy_geo
        self.force = force
        self.poll_s = poll_s
        self.extra_args = list(extra_args)
        self.job_id = job_id or datetime.now().strftime('%Y%m%d_%H%M%S')
        self.log = log
        self.state_path = self.work / '0_local_array_state.csv'
        self.stop_file = self.work / 'STOP'
        self._stage_lock = threading.Lock()
        self._state_lock = threading.Lock()
        self._procs = {}
        self._stop = threading.Event()     # start no new cases
        self._kill = threading.Event()     # kill the running cases (Ctrl+C)
        self.host = socket.gethostname()

    # ---- state file
    def record(self, case, status, **kw):
        row = {k: '' for k in STATE_FIELDS}
        row.update(case=case, status=status, job_id=self.job_id, host=self.host, threads=self.threads)
        row.update({k: ('' if v is None else v) for k, v in kw.items()})
        with self._state_lock:
            new = not self.state_path.exists()
            self.work.mkdir(parents=True, exist_ok=True)
            with open(self.state_path, 'a', newline='') as f:
                w = csv.DictWriter(f, fieldnames=STATE_FIELDS)
                if new:
                    w.writeheader()
                w.writerow(row)

    def read_state(self):
        """Last status of each case in the state file: {case number: row}."""
        last = {}
        if self.state_path.exists():
            with open(self.state_path, newline='') as f:
                for row in csv.DictReader(f):
                    last[int(row['case'])] = row
        return last

    # ---- staging
    def stage_case(self, n):
        """Copy case<N>.dat and its include files to the work folder (verified); returns the local dat path."""
        src_dat = self.batch / f'case{n}.dat'
        if not src_dat.exists():
            raise FileNotFoundError(src_dat)
        self.work.mkdir(parents=True, exist_ok=True)
        local_dat = self.work / src_dat.name
        copy_verified(src_dat, local_dat)
        for inc in includes_of(local_dat):
            src = (self.batch / inc).resolve()
            dst = (self.work / inc).resolve()
            if not src.exists():
                raise FileNotFoundError(f'case{n}: include {inc} not found ({src})')
            with self._stage_lock:          # shared include files: one copy at a time
                if dst.exists() and md5(dst) == md5(src):
                    continue
                copy_verified(src, dst)
        return local_dat

    # ---- one case
    def run_case(self, n):
        """Stage, run, copy back. Returns the final status string."""
        if self._stop.is_set():
            self.record(n, 'skipped', note='stopped before start')
            return 'skipped'
        t0 = datetime.now()
        log_name = f'local-{self.job_id}_{n}.out'
        try:
            local_dat = self.stage_case(n)
        except Exception as e:  # noqa: BLE001
            self.record(n, 'failed', start=t0.isoformat(timespec='seconds'), note=f'staging: {e}')
            self.log(f'case{n}: staging failed: {e}')
            return 'failed'
        for s in OUTPUT_SUFFIXES:           # stale outputs of an earlier local attempt
            p = self.work / f'case{n}{s}'
            if p.exists():
                p.unlink()
        self.record(n, 'running', start=t0.isoformat(timespec='seconds'))
        cmd = self.exe + ['-f', local_dat.name, '-parasol', str(self.threads), '-doms'] + self.extra_args
        log_path = self.work / log_name
        status, code, note = 'done', None, ''
        with open(log_path, 'w') as logf:
            proc = subprocess.Popen(cmd, cwd=str(self.work), stdout=logf, stderr=subprocess.STDOUT,
                                    stdin=subprocess.DEVNULL)
            self._procs[n] = proc
            try:
                deadline = time.time() + self.time_limit_s if self.time_limit_s else None
                while True:
                    try:
                        code = proc.wait(timeout=self.poll_s)
                        break
                    except subprocess.TimeoutExpired:
                        if deadline and time.time() > deadline:
                            proc.kill()
                            proc.wait()
                            status, note = 'timeout', f'killed after {self.time_limit_s} s'
                            break
                        if self._kill.is_set():
                            proc.kill()
                            proc.wait()
                            status, note = 'failed', 'killed by interrupt'
                            break
            finally:
                self._procs.pop(n, None)
        t1 = datetime.now()
        normal, steps = log_summary(log_path)
        if status == 'done' and (code != 0 or not normal):
            status, note = 'failed', f'exit code {code}, Normal Termination {"found" if normal else "not found"}'
        # copy back what exists (also for failed runs: the .out is what the post1 check reads)
        copied, copy_errors = [], []
        for s in OUTPUT_SUFFIXES:
            if s == '.geo' and not self.copy_geo:
                continue
            p = self.work / f'case{n}{s}'
            if p.exists():
                try:
                    copy_verified(p, self.batch / p.name)
                    copied.append(s)
                except Exception as e:  # noqa: BLE001
                    copy_errors.append(f'{p.name}: {e}')
        try:
            copy_verified(log_path, self.batch / log_name)
        except Exception as e:  # noqa: BLE001
            copy_errors.append(f'{log_name}: {e}')
        if copy_errors:
            status = 'copy_failed' if status == 'done' else status
            note = (note + '; ' if note else '') + 'copy back: ' + ' | '.join(copy_errors)
        elif status == 'done':
            for s in OUTPUT_SUFFIXES:  # copies verified on Z: (or .geo not wanted): free the local disk
                p = self.work / f'case{n}{s}'
                if p.exists() and (s in copied or (s == '.geo' and not self.copy_geo)):
                    p.unlink()
        elapsed = int((t1 - t0).total_seconds())
        self.record(n, status, start=t0.isoformat(timespec='seconds'), end=t1.isoformat(timespec='seconds'),
                    elapsed_s=elapsed, exit_code=code, normal_termination=normal, timesteps=steps, note=note)
        self.log(f'case{n}: {status} in {elapsed // 60} min {elapsed % 60:02d} s'
                 + (f', {steps} timesteps' if steps else '') + (f' ({note})' if note else ''))
        return status

    # ---- the array
    def plan(self, numbers):
        """
        Split the requested cases into (to run, skipped, missing dat files). Skipped (unless force):
        cases this scheduler recorded as done, and cases not run here whose .out and sr3 exist in
        the batch folder (e.g. from Sherlock). Cases that failed or timed out here are run again,
        even though their .out / sr3 were copied back.
        """
        state = self.read_state()
        run, skip, missing = [], [], []
        for n in numbers:
            last = state.get(n, {}).get('status')
            if not (self.batch / f'case{n}.dat').exists():
                missing.append(n)
            elif not self.force and (last == 'done' or (last in (None, 'skipped', 'queued') and outputs_present(self.batch, n))):
                skip.append(n)
            else:
                run.append(n)
        return run, skip, missing

    def run(self, numbers):
        """
        Run the given case numbers, at most `throttle` at a time. Returns {status: [cases]}.
        A STOP file in the work folder drains the queue; Ctrl+C kills the running cases and stops.
        """
        run, skip, missing = self.plan(numbers)
        self.work.mkdir(parents=True, exist_ok=True)
        if self.stop_file.exists():
            self.stop_file.unlink()
        self.log(f'job {self.job_id} on {self.host}: batch {self.name}, {len(run)} cases to run, '
                 f'{len(skip)} skipped (outputs present), {len(missing)} without dat file; '
                 f'throttle {self.throttle} x {self.threads} threads, time limit {self.time_limit_s} s')
        self.log(f'work folder {self.work}; create {self.stop_file} to stop after the running cases')
        for n in skip:
            self.record(n, 'skipped', note='outputs present in the batch folder')
        for n in missing:
            self.record(n, 'failed', note='no dat file')
        results = {}
        queue = list(run)
        for n in queue:
            self.record(n, 'queued')

        def worker(n):
            return n, self.run_case(n)

        try:
            with ThreadPoolExecutor(max_workers=self.throttle) as pool:
                futures = []
                while queue or futures:
                    while queue and len([f for f in futures if not f.done()]) < self.throttle and not self._stop.is_set():
                        futures.append(pool.submit(worker, queue.pop(0)))
                    if self.stop_file.exists() and not self._stop.is_set():
                        self.log('STOP file found: no new cases will start')
                        self._stop.set()
                    for f in [f for f in futures if f.done()]:
                        n, status = f.result()
                        results.setdefault(status, []).append(n)
                        futures.remove(f)
                    if self._stop.is_set() and queue:
                        for n in queue:
                            self.record(n, 'skipped', note='stopped before start')
                        results.setdefault('skipped', []).extend(queue)
                        queue = []
                    if futures:
                        time.sleep(min(self.poll_s, 1.0))
        except KeyboardInterrupt:
            self.log('interrupted: killing the running cases')
            self._stop.set()
            self._kill.set()
            for proc in list(self._procs.values()):
                try:
                    proc.kill()
                except OSError:
                    pass
            raise
        for n in skip:
            results.setdefault('skipped', []).append(n)
        for n in missing:
            results.setdefault('failed', []).append(n)
        self.summary(results)
        return results

    def summary(self, results):
        counts = ', '.join(f'{k} {len(v)}' for k, v in sorted(results.items()))
        self.log(f'job {self.job_id} finished: {counts}')
        redo = sorted(set(results.get('failed', []) + results.get('timeout', []) + results.get('copy_failed', [])))
        if redo:
            self.log(f'to resubmit: --array={compress_ranges(redo)}%{self.throttle}')


# ----------------------------------------------------------------------------- notebook helpers
SCRIPT_PATH = Path(__file__).absolute().parents[1] / 'scripts' / 'local_submit_stars_array.py'   # absolute, not resolve: keep the drive letter


def build_command(batch_folder, array, threads=8, time_limit='1:00:00', work_root=None, copy_geo=True,
                  force=False, job_id=None, exe=None, python=None, extra=''):
    """The command line of local_submit_stars_array.py for these settings (a list for subprocess)."""
    cmd = [python or sys.executable, str(SCRIPT_PATH), str(batch_folder), '--array', str(array),
           '--threads', str(threads), '--time', str(time_limit)]
    if work_root:
        cmd += ['--work-dir', str(work_root)]
    if not copy_geo:
        cmd.append('--no-geo')
    if force:
        cmd.append('--force')
    if job_id:
        cmd += ['--job-id', str(job_id)]
    if exe:
        cmd += ['--exe', str(exe)]
    if extra:
        cmd += ['--extra', str(extra)]
    return cmd


def launch_detached(cmd, console_log):
    """
    Start a command so that it survives the end of the calling process (a notebook kernel, a
    terminal). Returns the pid. stdout/stderr go to console_log.

    On Windows the process is created through WMI (Win32_Process.Create, called from PowerShell):
    the new process is then a child of the WMI service, outside the caller's process tree and job
    object. A plain subprocess with DETACHED_PROCESS is not enough: Jupyter kills the kernel's
    whole tree on shutdown (seen 2026-11-20, 03_results/2026-11-20_local_stars_test/). The command
    line is written to a .cmd file next to console_log (same stem) and run with cmd.exe /c.
    Elsewhere: subprocess.Popen with start_new_session=True.
    """
    console_log = Path(console_log)
    console_log.parent.mkdir(parents=True, exist_ok=True)
    if os.name != 'nt':
        with open(console_log, 'a') as f:
            return subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                    start_new_session=True).pid
    quoted = subprocess.list2cmdline(cmd).replace('%', '%%')   # C-runtime quoting; %% so cmd.exe keeps the % of --array 1-N%K
    cmd_file = console_log.with_suffix('.cmd')
    cmd_file.write_text('@echo off\r\n' + f'{quoted} >> "{console_log}" 2>&1\r\n', newline='')
    ps = ("$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create "
          f"-Arguments @{{CommandLine='cmd.exe /c \"{cmd_file}\"'}}; "
          "if ($r.ReturnValue -ne 0) { throw ('Win32_Process.Create failed: ' + $r.ReturnValue) }; $r.ProcessId")
    out = subprocess.run(['powershell.exe', '-NoProfile', '-NonInteractive', '-Command', ps],
                         capture_output=True, text=True)
    if out.returncode != 0 or not out.stdout.strip().isdigit():
        raise RuntimeError(f'launch_detached failed: {out.stdout} {out.stderr}')
    return int(out.stdout.strip())     # the pid of cmd.exe; the python child is in its tree (kill_tree covers both)


def pid_running(pid):
    """True if a process with this pid exists (Windows: tasklist; else os.kill 0)."""
    try:
        if os.name == 'nt':
            out = subprocess.run(['tasklist', '/FI', f'PID eq {int(pid)}', '/NH'], capture_output=True, text=True).stdout
            return str(int(pid)) in out
        os.kill(int(pid), 0)
        return True
    except (OSError, ValueError):
        return False


def alive_jobs(work_folder):
    """
    Jobs of a batch whose scheduler process is still alive: [(job_id, pid)], from the
    0_local_array_<jobid>.pid files in the work folder (written by the script at start, and by
    the notebook at launch). Dead pids are ignored. Used to refuse a second submission on the
    same batch while one is running (both would start the same queued cases).
    """
    found = []
    for f in sorted(Path(work_folder).glob('0_local_array_*.pid')):
        try:
            pid = int(f.read_text().strip())
        except (OSError, ValueError):
            continue
        if pid_running(pid):
            found.append((f.stem.replace('0_local_array_', ''), pid))
    return found


def kill_tree(pid):
    """Kill a process and its children (the scheduler and its STARS runs)."""
    if os.name == 'nt':
        return subprocess.run(['taskkill', '/PID', str(int(pid)), '/T', '/F'], capture_output=True, text=True).stdout
    os.kill(int(pid), 9)
    return f'killed {pid}'


def summarize_state(state_path, job_id=None):
    """
    Progress of a batch from its state csv: (per-case table with the last row of each case, counts by status).
    With job_id only that job's rows count. Needs pandas.
    """
    import pandas as pd
    cols = STATE_FIELDS
    if not Path(state_path).exists():
        return pd.DataFrame(columns=cols), {}
    df = pd.read_csv(state_path, dtype=str, keep_default_na=False)
    if job_id:
        df = df[df['job_id'] == str(job_id)]
    if df.empty:
        return pd.DataFrame(columns=cols), {}
    last = df.groupby('case', sort=False).tail(1).copy()
    last['case'] = last['case'].astype(int)
    last = last.sort_values('case').reset_index(drop=True)
    counts = last['status'].value_counts().to_dict()
    return last, counts


def progress_report(state_path, job_id=None, throttle=None):
    """A few lines on where a job stands: counts, running cases with their elapsed time, mean run time, ETA."""
    last, counts = summarize_state(state_path, job_id)
    if last.empty:
        return 'no state yet'
    now = datetime.now()
    lines = ['status: ' + ', '.join(f'{k} {v}' for k, v in sorted(counts.items()))]
    running = last[last['status'] == 'running']
    if len(running):
        el = [(now - datetime.fromisoformat(t)).total_seconds() / 60 for t in running['start']]
        lines.append('running: ' + ', '.join(f'case{c} ({m:.0f} min)' for c, m in zip(running['case'], el)))
    done = last[last['status'] == 'done']
    if len(done):
        mean_min = done['elapsed_s'].astype(float).mean() / 60
        lines.append(f'mean run time of the done cases: {mean_min:.1f} min')
        remaining = counts.get('queued', 0) + len(running)
        k = throttle or max(len(running), 1)
        if remaining:
            lines.append(f'about {remaining * mean_min / k / 60:.1f} h left for {remaining} cases at {k} at a time')
    return '\n'.join(lines)

