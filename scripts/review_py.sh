#!/bin/bash
# Run python in the review environment (scripts/review_env.sh) with the EXFOR database the build used.
#   X43I_DATAPATH=... scripts/review_py.sh -m nn_corpora.review.trace O0393005
# X43I_DATAPATH must be set (scripts/setup_exfor_db.sh): trace replays read EXFOR, and x4i3 must not fall back to
# another database. Optional: REVIEW_ENV (the environment, default .venv-review), NN_REVIEW_CACHE (KD03 cache,
# default build/review/kd03_cache), NN_TALYS_DIR.
ROOT=$(cd "$(dirname "$0")/.." && pwd)
: "${X43I_DATAPATH:?export X43I_DATAPATH (the EXFOR database of the build) first}"
export X43I_DATAPATH
export NN_REVIEW_CACHE=${NN_REVIEW_CACHE:-$ROOT/build/review/kd03_cache}
export PYTHONPATH=$ROOT/src${PYTHONPATH:+:$PYTHONPATH}
export MPLBACKEND=${MPLBACKEND:-Agg} PYTHONDONTWRITEBYTECODE=1
N=${SLURM_CPUS_PER_TASK:-2}
export OMP_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N MKL_NUM_THREADS=$N
ulimit -c 0
exec env -u LD_LIBRARY_PATH "${REVIEW_ENV:-$ROOT/.venv-review}/bin/python" "$@"
