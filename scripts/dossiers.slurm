#!/bin/bash
#SBATCH -J dossier
#SBATCH -A frib-nodes
#SBATCH --partition general
#SBATCH -t 6:00:00
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -o logs/dossier_%A_%a.out
# Execute the system dossiers (scripts/make_dossiers.py list gives the task indices) and export HTML to OUT
# (default build/dossiers in the worktree). Submit from a directory with a logs/ subdirectory, with NN_X4DB
# exported (scripts/review_py.sh), and NN_TALYS_DIR if external/talys is not checked out (D(E) of the averages):
#   env -u LD_LIBRARY_PATH sbatch --array=0-92%30 scripts/dossiers.slurm WORKTREE [OUT]
# or one system:  sbatch scripts/dossiers.slurm WORKTREE OUT elm Ca_40
ulimit -c 0
WT=${1:?worktree}; OUT=${2:-$1/build/dossiers}
cd "$WT" || exit 2
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=2"
if [ -n "$3" ]; then
  exec scripts/review_py.sh scripts/make_dossiers.py run --system "$3" "$4" --out "$OUT"
fi
exec scripts/review_py.sh scripts/make_dossiers.py run --task "$SLURM_ARRAY_TASK_ID" --out "$OUT"
