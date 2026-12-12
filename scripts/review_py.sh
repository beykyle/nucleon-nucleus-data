#!/bin/bash
# Run python in the review environment (scripts/review_env.sh) with the fixed EXFOR database (never the shared one).
#   scripts/review_py.sh -m nn_corpora.review.trace O0393005
ROOT=$(cd "$(dirname "$0")/.." && pwd)
export X43I_DATAPATH=${X43I_DATAPATH:-/mnt/gs21/scratch/beyerkyl/x4db_fix/X4-2025-12-31}
export NN_TALYS_DIR=${NN_TALYS_DIR:-/mnt/ufs18/rs/reactiontheoryinitiative/nucleon_nucleus_data/external/talys}
export NN_REVIEW_CACHE=${NN_REVIEW_CACHE:-/mnt/gs21/scratch/beyerkyl/chain/review/kd03_cache}
export PYTHONPATH=$ROOT/src${PYTHONPATH:+:$PYTHONPATH}
export MPLBACKEND=${MPLBACKEND:-Agg} PYTHONDONTWRITEBYTECODE=1
N=${SLURM_CPUS_PER_TASK:-2}
export OMP_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N MKL_NUM_THREADS=$N
ulimit -c 0
exec env -u LD_LIBRARY_PATH "${REVIEW_ENV:-/mnt/gs21/scratch/beyerkyl/chain/review/env}/bin/python" "$@"
