#!/bin/bash
# Run one of the headless post-processing scripts of 02_code/scripts/ on Sherlock, reading Oak
# directly (avoids the transient read errors of the Windows Z: mount).
#
# Submit with --chdir=<results folder on Oak>, from anywhere (or from the results folder without
# --chdir); $1 = script name in 02_code/scripts, the rest are its arguments (the results folder
# is passed automatically as the first argument). The job log is written to the results folder.
#
#   ROOT=/oak/stanford/groups/jcaers/jding/GitHub_Oak/CMG_simulation_processing
#   RES=$ROOT/01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params2_dat_files
#   W=$ROOT/02_code/scripts/sherlock_post_wrapper.sbatch
#   sbatch --chdir=$RES $W sherlock_post_check_out_sr3_files.py --prefix DGSA_select_params2            # post1 check
#   sbatch --chdir=$RES $W sherlock_post_check_out_sr3_files.py --prefix DGSA_select_params2 --cases 1-600
#   sbatch --chdir=$RES $W sherlock_post_delta_CFS.py --prefix DGSA_select_params2
#   sbatch --chdir=$RES $W sherlock_post_delta_FST.py --prefix DGSA_select_params2
#   chained to a simulation array:  sbatch --dependency=afterany:$JOB --chdir=$RES $W sherlock_post_check_out_sr3_files.py --prefix ...
#
# Python: needs Python >= 3.8 with h5py, pandas, numpy, scipy, tqdm. One-time setup on a login node:
#   ml python/3.12 && pip install --user h5py pandas numpy scipy tqdm
# Plain `python` is the system Python 2.7 on Sherlock; this script calls python3 (override: PYTHON=...).
#
#SBATCH --job-name=post_run
#SBATCH --partition=serc
#SBATCH --time=4:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=slurm-post_run-%j.out

set -euo pipefail
ml python/3.12

SCRIPT="${1:?usage: sbatch sherlock_post_wrapper.sbatch <script.py> [args...]}"
shift
RESULTS="$PWD"   # the job's working directory: --chdir if given, else the submit folder

# repo root: walk up from the results folder until 02_code/ is found (override with REPO=/path sbatch ...)
if [ -z "${REPO:-}" ]; then
    REPO="$RESULTS"
    while [ "$REPO" != "/" ] && [ ! -d "$REPO/02_code" ]; do REPO="$(dirname "$REPO")"; done
fi
RUNNER="$REPO/02_code/scripts/$SCRIPT"
[ -f "$RUNNER" ] || { echo "runner not found: $RUNNER (set REPO=<repo root>)"; exit 1; }

PY="${PYTHON:-python3}"
"$PY" -c 'import sys; assert sys.version_info >= (3, 8), sys.version' \
    || { echo "need Python >= 3.8, got: $("$PY" --version 2>&1)"; exit 1; }
"$PY" -c 'import h5py, pandas, numpy, tqdm' \
    || { echo "missing Python packages; run once on a login node:  ml python/3.12 && pip install --user h5py pandas numpy scipy tqdm"; exit 1; }

echo "runner:  $RUNNER"
echo "results: $RESULTS"
echo "python:  $("$PY" --version 2>&1) ($(command -v "$PY"))"
echo "args:    $*"
"$PY" "$RUNNER" "$RESULTS" --no-progress "$@"
