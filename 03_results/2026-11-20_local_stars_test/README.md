# Running STARS on SE3-TS2 (Windows) instead of Sherlock: test and local array scheduler (2026-11-20)

Question (human): can multiple simulations run on this machine without going to Sherlock, and
can a Slurm-array-like scheduler (submit, throttle, run continuously) be made for it?

## The machine and the license

- SE3-TS2: Dell PowerEdge R7525, 2 x AMD EPYC 7713 (128 cores, 256 logical), 512 GB RAM, D: local disk
  with 3.9 TB free. It is a shared terminal server: 3 other users logged in on 2026-11-20, about 40-50 cores
  busy with their python jobs and one 8-core process.
- CMG 2024.20 installed, `C:\Program Files\CMG\STARS\2024.20\Win_x64\EXE\st202420.exe` (`CMG_HOME`).
  Sherlock runs STARS 2025.20.
- License: RLM `28000@ERE-License.stanford.edu` (`CMG_LIC_HOST`), ISV cmgl. Features solve_stars 3000 and
  solve_parallel 6000 seats, 0 in use on 2026-11-20 (query: `rlmutil rlmstat -a -c 28000@ERE-License.stanford.edu`
  in `C:\Program Files\CMG\RLMSecure\Win_x64\`). This is a different pool from the 200 Sherlock licenses, so
  local runs do not compete with the GA batches.

## Test 1: gen013 case1 run locally with the Sherlock command (`timing.txt`, `local_case1_console.log`)

case1.dat of `GA_run01_stage2_gen013_dat_files` (realization 812) and its 8 include files were copied to D:
(md5 verified) and run with `st202420.exe -f case1.dat -parasol 8 -doms`, the command of
`0_submit_parallel_command.sbatch`.

| | local SE3-TS2, STARS 2024.20 | Sherlock, STARS 2025.20 (job 52970972_1) |
|---|---|---|
| wall time | 24 min 17 s | 21 min 8 s |
| peak working set | 12.0 GB (3.9 GB after 1 min, 6.5 GB after 4 min) | 16 GB requested |
| timesteps / Newton iterations / solver failures | 66 / 84 / 79 | 66 / 84 / 79 |
| warnings / errors | 5 / 0 | 5 / 0 |

sr3 comparison (`compare_sr3.py`, `compare_wells.py`, `compare_sr3_case1.log`): both files have the same 89 datasets.
Group time series and all spatial properties (initial and final time, including the stress tensor outputs) agree to
1e-16 or exactly; the well and layer time series agree to 6e-16 variable by variable. 2025.20 only writes two extra
bookkeeping variables, `IWLLCN` (WELLS) and `WINDEX` (LAYERS). Conclusion: the two versions give the same results
for this model, and local results can be mixed with Sherlock results.

## Test 2: the local array scheduler on 3 shortened cases (`scheduler_test.log`, `scheduler_state.csv`)

`02_code/scripts/local_submit_stars_array.py` (logic in `02_code/src/local_stars_array.py`, tests in
`02_code/tests/test_local_stars_array.py`, 10 tests with a fake simulator) does what
`sbatch --array=1-N%K 0_submit_parallel_command.sbatch` does on Sherlock:

- `--array 1-120%8`: the cases queue, at most K run at once, the next starts when any ends (thread pool).
- The batch folder on Z: is read only. Each case is staged to `~/local_stars_runs/<batch>/` with its include files
  mirrored next to it (`../data_gridfiles`, `../data_properties`, md5-verified copies, shared files copied once).
  STARS runs on D:, and case<N>.out / .sr3 / .geo and the console log `local-<jobid>_<N>.out` (the slurm-<job>_<N>.out
  equivalent) are copied back to the batch folder with md5 verification (read back from Z:). Reason: writing the
  60-150 MB result files directly over the Z: SMB mount risks the NUL-block damage in FACTS.
- `--time 1:00:00` per case (kill = Slurm TIMEOUT), `--threads 8`, skip of cases that are done (from Sherlock or an
  earlier local job) unless `--force`, failed/timed-out cases listed with the `--array` to resubmit, a `STOP` file to
  drain the queue, Ctrl+C to kill, a state csv per batch, `--dry-run`.

Test: case1 of gen013 with the end date changed from 2060 to 2030-04-01 (90 days), as cases 1-3 of a scratch batch,
`--array 1-3%3 --threads 4 --time 20:00`. Two jobs:
- Job 20261120_151821: the 3 cases ran together (3 x 4 threads, 4.1 GB each after 1.6 min) and ended normally after
  12 min 12 s, but the scheduler marked them 'failed (exit code 0, Normal Termination not found)'. Cause: the Windows
  build prints no 'End of Simulation: Normal Termination' block (and no 'Timesteps:' statistics) on the console; it
  ends with 'Stopping end time reached   time = ... days' and 'Elapsed Time to End of Run'. The Linux build on
  Sherlock prints both. `log_summary` now accepts either marker (test added); timesteps stays empty for Windows runs
  (the post1 check gets them from the .out, which is the same on both systems).
- Job 20261120_153646 (`--no-geo`, same cases, which the scheduler re-ran because their last state was 'failed'):
  all 3 'done' in 11 min 33-42 s, .out / .sr3 / console log copied back with md5 verification, local copies removed.
  The 90-day runs take half the time of the 30-year run: the geomechanics initialisation dominates short runs.
A dry run on the finished gen013 batch skipped all 1200 cases (17 s to stat the folder over Z:).

## Test 3: the notebook `02_code/notebooks/pre4_local_submit_stars_array.ipynb`

The notebook wraps the scheduler: Step 0 inputs (batch prefix, `array` in Slurm syntax with the throttle, threads, time limit, geo copy, force),
Step 1 dry run (to run / skipped / missing, include files of the first case), Step 2 submit (launches the script detached, writes
`0_local_array_<jobid>.pid` in the work folder), Step 3 progress (last status per case, running cases with elapsed time, mean run time,
ETA, tail of the job log; finds the most recent job of the batch after a kernel restart), Step 4 stop (`drain` = STOP file, `kill` =
taskkill of the process tree), Step 5 resubmit list and run-time statistics. Executed headlessly with nbconvert on the 3-case scratch
batch (`nb_test_executed.ipynb`): every cell ran. Two launches:
- Job 20261120_161451 was started as a detached subprocess (DETACHED_PROCESS, new process group) and died when nbconvert shut the
  kernel down, before any case had started (state rows stop at `queued`; Jupyter kills the kernel's process tree).
- `launch_detached` now starts the scheduler through WMI (`Win32_Process.Create` via PowerShell, a `.cmd` wrapper with `%` doubled so
  the `%K` throttle survives cmd.exe). Job 20261120_162107, started this way, kept running after the kernel exit: 3 STARS processes
  45 s later, all 3 cases done in 11 min 33 s and copied back (`scheduler_test.log`, `scheduler_state.csv`). The pid recorded is
  that of the cmd.exe wrapper; Step 4 `kill` uses `taskkill /T` on it.

Review of the notebook approach (human question, 2026-11-20): acceptable because the notebook holds no state the job needs (script +
state csv + pid files in the work folder); the one hazard was running Step 2 twice, which would start two schedulers on the same
queued cases. Guard added: the script writes its pid file and refuses to start while another scheduler of the batch is alive
(`--allow-parallel` overrides); Step 2 checks the same (`allow_parallel`). Verified with nbconvert and a fake live pid file
(`nb_test_guard_executed.ipynb`): Step 2 prints 'NOT started' and no STARS process is launched.

## Capacity: what the machine can take over from Sherlock

About 8 threads and 12 GB per case (Test 1). Leaving the other users their 40-50 cores, 8-10 cases at once is
reasonable: at 20-25 min per case that is 20-30 cases per hour, against about 57 per hour for gen013 on Sherlock
(1200 cases in 21 h with the 190 throttle). So the workstation suits reruns of timed-out / failed cases, diagnostics
and batches of a few hundred cases; a 4800-case generation would take about a week here.

## Files

`timing.txt`, `local_case1_console.log` (Test 1), `compare_sr3.py`, `compare_wells.py`, `compare_sr3_case1.log`,
`scheduler_test.log`, `scheduler_state.csv`, `local_short_case1_console.log` (Test 2). The sr3/geo of the test runs are not kept (scratch).
