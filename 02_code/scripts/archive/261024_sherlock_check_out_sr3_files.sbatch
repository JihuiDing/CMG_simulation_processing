#!/bin/bash
# Check the .out and sr3 files of a simulation batch on Sherlock, reading Oak directly
# (headless version of post1_check_out_sr3_files.ipynb; see post_run_sim_check.py).
#
# Submit with --chdir=<results folder on Oak>, from anywhere (or from the results folder without
# --chdir), after (or chained to) the simulation array. The job log is written to the results folder.
#
#   ROOT=/oak/stanford/groups/jcaers/jding/GitHub_Oak/CMG_simulation_processing
#   RES=$ROOT/01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files
#   sbatch --chdir=$RES $ROOT/02_code/scripts/sherlock_post1_check.sbatch DGSA_select_params 1-600
#   JOB=$(cd $RES && sbatch --parsable submit_parallel_command.sh)   # simulation array: it does cd "$SLURM_SUBMIT_DIR", so submit it from $RES
#   sbatch --dependency=afterany:$JOB --chdir=$RES $ROOT/02_code/scripts/sherlock_post1_check.sbatch DGSA_select_params 601-800
#
# Arguments: $1 = file name prefix (e.g. DGSA_select_params); $2 = cases ('1-600', '1,5,9-12',
# or a csv with a 'case' column; omit for every case in the folder). Further arguments are
# passed to post_run_sim_check.py (e.g. --no-update, --target-end-date '').
#
# Python: needs Python >= 3.8 with h5py, pandas, numpy, tqdm. One-time setup on a login node:
#   ml python/3.12 && pip install --user h5py pandas numpy tqdm
# The script calls python3 (plain `python` is the system Python 2.7 on Sherlock). Another
# interpreter: PYTHON=/path/to/python sbatch ... ; another module: edit the `ml` line below.
#
#SBATCH --job-name=post1_check
#SBATCH --partition=serc
#SBATCH --time=2:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=slurm-post1_check-%j.out

set -euo pipefail
ml python/3.12

PREFIX="${1:?usage: sbatch sherlock_post1_check.sbatch <prefix> [cases] [extra args]}"
CASES="${2:-}"
shift $(( $# >= 2 ? 2 : $# ))

RESULTS="$PWD"   # the job's working directory: --chdir if given, else the submit folder

# repo root: walk up from the results folder until 02_code/ is found (override with REPO=/path sbatch ...)
if [ -z "${REPO:-}" ]; then
    REPO="$RESULTS"
    while [ "$REPO" != "/" ] && [ ! -d "$REPO/02_code" ]; do REPO="$(dirname "$REPO")"; done
fi
RUNNER="$REPO/02_code/scripts/post_run_sim_check.py"
[ -f "$RUNNER" ] || { echo "runner not found: $RUNNER (set REPO=<repo root>)"; exit 1; }

# `python` on Sherlock is the system Python 2.7 even after `ml python/3.12`; the module provides python3
PY="${PYTHON:-python3}"
"$PY" -c 'import sys; assert sys.version_info >= (3, 8), sys.version'     || { echo "need Python >= 3.8, got: $("$PY" --version 2>&1) (set PYTHON=/path/to/python3 or load another module)"; exit 1; }
"$PY" -c 'import h5py, pandas, numpy, tqdm'     || { echo "missing Python packages; run once on a login node:  ml python/3.12 && pip install --user h5py pandas numpy tqdm"; exit 1; }

echo "runner:  $RUNNER"
echo "results: $RESULTS"
echo "python:  $("$PY" --version 2>&1) ($(command -v "$PY"))"
if [ -n "$CASES" ]; then
    "$PY" "$RUNNER" "$RESULTS" --prefix "$PREFIX" --cases "$CASES" --no-progress "$@"
else
    "$PY" "$RUNNER" "$RESULTS" --prefix "$PREFIX" --no-progress "$@"
fi
