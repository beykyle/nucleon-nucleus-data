#!/bin/bash
#SBATCH -J kd03cache
#SBATCH -A frib-nodes
#SBATCH --partition general
#SBATCH -t 2:00:00
#SBATCH -c 2
#SBATCH --mem=12G
#SBATCH -o logs/kd03_%A_%a.out
# KD03 cache of the review figures, one task per array index (scripts/kd03_cache.py --list gives the count). Submit
# from a directory with a logs/ subdirectory, with X43I_DATAPATH (and NN_REVIEW_CACHE, optionally) exported:
#   env -u LD_LIBRARY_PATH sbatch --array=0-N%40 scripts/kd03_cache.slurm WORKTREE
ulimit -c 0
WT=${1:?worktree}
cd "$WT" || exit 2
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=2"
exec scripts/review_py.sh scripts/kd03_cache.py --task "$SLURM_ARRAY_TASK_ID"
