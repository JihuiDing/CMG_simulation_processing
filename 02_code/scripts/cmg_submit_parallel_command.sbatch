#!/bin/bash
#SBATCH --job-name=run_cases
#SBATCH --partition=serc
#SBATCH --time=2:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=1-400%190
#
# One Slurm array over all cases, throttled with %190: at most 190 tasks run at once (the CMG
# license pool on Sherlock is 200), and a new task starts as soon as any task finishes. No timer
# or manual chunking is needed. Submit from the batch folder <prefix>_dat_files (the script uses
# SLURM_SUBMIT_DIR): the cd line below goes there (the GA pre3 notebook writes the batch's folder
# into it); the other commands take the case count and the prefix from the folder, so they work
# for any batch unchanged (--array on the command line overrides the line above):
#
#   ROOT=/oak/stanford/groups/jcaers/jding/GitHub_Oak/CMG_simulation_processing
#   cd $ROOT/01_data/geothermal_Vienna/processed/pre_sim_dat_files/<prefix>_dat_files
#   N=$(ls case*.dat | wc -l); PREFIX=$(basename "$PWD" _dat_files)
#   JOB=$(sbatch --parsable --array=1-$N%190 0_submit_parallel_command.sbatch)
#   sbatch --dependency=afterany:$JOB --chdir=$PWD $ROOT/02_code/scripts/sherlock_post_wrapper.sbatch sherlock_post_check_out_sr3_files.py --prefix $PREFIX
#
# Lower the throttle (e.g. %150) if other CMG jobs share the licenses. Sherlock rejects job
# scripts that pause or wait in a loop, so there is no in-job retry: a task that gets no
# license exits without writing case<N>.out; the post1 check lists such cases, resubmit them with
#   sbatch --array=<list of case numbers> 0_submit_parallel_command.sbatch

module use /home/groups/sh_s-dss/share/sdss/modules/modulefiles
module load CMG/2025

CMG_EXE="/home/groups/sh_s-dss/share/sdss/software/x86_64_arch/CMG/2025.104/stars/2025.20/linux_x64/exe/st202520.exe"
DAT="case${SLURM_ARRAY_TASK_ID}.dat"

cd "$SLURM_SUBMIT_DIR" || exit 1
[ -f "$DAT" ] || { echo "missing $DAT"; exit 1; }
"$CMG_EXE" -f "$DAT" -parasol "$SLURM_CPUS_PER_TASK" -doms
