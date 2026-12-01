#!/usr/bin/env python3
"""
Submit a batch of CMG STARS cases on this Windows workstation like a throttled Slurm array
(the local counterpart of `sbatch --array=1-N%K 0_submit_parallel_command.sbatch`).

    python local_submit_stars_array.py <batch folder> --array 1-120%8 --threads 8 --time 1:00:00

<batch folder> is the <prefix>_dat_files folder on Z: (read only here). Each case is staged
to ~/local_stars_runs/<batch name>/ with its include files, runs there with
`st202420.exe -f case<N>.dat -parasol <threads> -doms`, and case<N>.out / .sr3 / .geo plus the
console log local-<jobid>_<N>.out are copied back to the batch folder with md5 verification.
At most K cases run at once; the next one starts when any case ends. Cases whose .out and sr3
already exist in the batch folder are skipped (use --force to rerun them). Failed and timed-out
cases are listed at the end with the --array to resubmit them.

--array without numbers ('%8') means every case<N>.dat in the folder. Without --array all cases
run, 8 at a time. Budget on SE3-TS2 (128 cores shared with other users): about 8 threads and
12 GB per case, 8-10 cases at once (03_results/2026-11-20_local_stars_test/).

Stop: create the file STOP in the work folder (printed at start) to let the running cases finish
and start no new ones; Ctrl+C kills the running cases. To run detached from the console:

    Start-Process -WindowStyle Hidden C:\\ProgramData\\anaconda3\\python.exe -ArgumentList
        '<repo>\\02_code\\scripts\\local_submit_stars_array.py','<batch folder>','--array','1-120%8'

and follow 0_local_array_<jobid>.log in the work folder. Details: 02_code/src/local_stars_array.py.
"""
import argparse
import os
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from local_stars_array import (DEFAULT_EXE, LocalStarsArray, alive_jobs, cases_in_folder,  # noqa: E402
                               parse_array, parse_time_limit)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('batch_folder', help='<prefix>_dat_files folder with case<N>.dat files')
    ap.add_argument('--array', default='%8', help="Slurm syntax: '1-600', '1,5,9-12', '1-4800%%10', '%%8' (all cases)")
    ap.add_argument('--throttle', type=int, help='cases at once (overrides the %%K of --array; default 8)')
    ap.add_argument('--threads', type=int, default=8, help='-parasol threads per case (default 8, as on Sherlock)')
    ap.add_argument('--time', default='1:00:00', help='wall-time limit per case, Slurm syntax (default 1:00:00)')
    ap.add_argument('--work-dir', help='local work root (default ~/local_stars_runs); never a Z: path')
    ap.add_argument('--exe', default=str(DEFAULT_EXE), help='STARS executable')
    ap.add_argument('--no-geo', action='store_true', help='do not copy case<N>.geo back to the batch folder')
    ap.add_argument('--force', action='store_true', help='rerun cases whose outputs already exist')
    ap.add_argument('--dry-run', action='store_true', help='show what would run and exit')
    ap.add_argument('--extra', default='', help='extra STARS command-line arguments (quoted string)')
    ap.add_argument('--job-id', help='job id for the log / console file names (default: a timestamp)')
    ap.add_argument('--allow-parallel', action='store_true',
                    help='start although another scheduler is running on this batch (default: refuse)')
    args = ap.parse_args(argv)

    batch = Path(args.batch_folder)
    if not batch.is_dir():
        ap.error(f'not a folder: {batch}')
    numbers, throttle = parse_array(args.array, cases_in_folder(batch))
    throttle = args.throttle or throttle or 8
    work_root = Path(args.work_dir) if args.work_dir else Path.home() / 'local_stars_runs'
    if str(work_root.resolve()).lower().startswith('z:'):
        ap.error('the work folder must be a local disk, not Z: (see 00_project/FACTS.md on NUL-block copies)')
    if not Path(args.exe).exists():
        ap.error(f'STARS executable not found: {args.exe}')
    n_cpu = os.cpu_count() or 1
    if throttle * args.threads > n_cpu:
        print(f'warning: {throttle} x {args.threads} threads exceeds the {n_cpu} logical processors')

    job = LocalStarsArray(batch, work_root=work_root, exe=args.exe, threads=args.threads, throttle=throttle,
                          time_limit_s=parse_time_limit(args.time), copy_geo=not args.no_geo, force=args.force,
                          extra_args=args.extra.split(), job_id=args.job_id)
    run, skip, missing = job.plan(numbers)
    if args.dry_run:
        print(f'batch {job.name}: {len(numbers)} cases requested; {len(run)} would run, {len(skip)} skipped '
              f'(outputs present), {len(missing)} without dat file; throttle {throttle} x {args.threads} threads, '
              f'time limit {args.time}; work folder {job.work}')
        if run:
            print('to run:', ', '.join(f'case{n}' for n in run[:20]) + (' ...' if len(run) > 20 else ''))
        if missing:
            print('missing dat files:', missing[:20])
        return 0

    job.work.mkdir(parents=True, exist_ok=True)
    others = [(j, pid) for j, pid in alive_jobs(job.work) if j != job.job_id]
    if others and not args.allow_parallel:
        ap.error('a scheduler is already running on this batch: ' + ', '.join(f'job {j} (pid {pid})' for j, pid in others)
                 + '. Wait for it, stop it (STOP file in the work folder), or pass --allow-parallel.')
    (job.work / f'0_local_array_{job.job_id}.pid').write_text(str(os.getpid()))
    log_path = job.work / f'0_local_array_{job.job_id}.log'

    def log(msg):
        line = f'{datetime.now():%Y-%m-%d %H:%M:%S}  {msg}'
        print(line, flush=True)
        with open(log_path, 'a') as f:
            f.write(line + '\n')

    job.log = log
    log('command: ' + ' '.join(sys.argv))
    try:
        results = job.run(numbers)
    finally:
        (job.work / f'0_local_array_{job.job_id}.pid').unlink(missing_ok=True)   # gone = finished
    bad = len(results.get('failed', [])) + len(results.get('timeout', [])) + len(results.get('copy_failed', []))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
