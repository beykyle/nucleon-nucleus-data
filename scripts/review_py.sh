#!/bin/bash
# Run python in the review environment (scripts/review_env.sh) with the EXFOR database the build used.
#   NN_X4DB=<the build's X43I_DATAPATH> scripts/review_py.sh -m nn_corpora.review.trace O0393005
# NN_X4DB is required and becomes X43I_DATAPATH: trace replays read EXFOR, and an X43I_DATAPATH inherited from a
# login profile (slurm jobs run login shells) can name another database, where some index rows have no data set.
# Optional: REVIEW_ENV (the environment, default .venv-review), NN_REVIEW_CACHE (KD03 cache, default
# build/review/kd03_cache), NN_TALYS_DIR (a TALYS tree whose structure/ data give the level spacing D(E) of the
# sigma_tot averages; without it, when external/talys is not checked out, the averages fall back to I = 0.05 E).
ROOT=$(cd "$(dirname "$0")/.." && pwd)
export X43I_DATAPATH="${NN_X4DB:?set NN_X4DB to the EXFOR database the data were built with}"
export NN_REVIEW_CACHE=${NN_REVIEW_CACHE:-$ROOT/build/review/kd03_cache}
export PYTHONPATH=$ROOT/src${PYTHONPATH:+:$PYTHONPATH}
export MPLBACKEND=${MPLBACKEND:-Agg} PYTHONDONTWRITEBYTECODE=1
N=${SLURM_CPUS_PER_TASK:-2}
export OMP_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N MKL_NUM_THREADS=$N
ulimit -c 0
exec env -u LD_LIBRARY_PATH "${REVIEW_ENV:-$ROOT/.venv-review}/bin/python" "$@"
