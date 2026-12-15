#!/bin/bash
# Build the review environment (nn_corpora[review]: review items, HTML dossiers, traces, KD03 overlays) in a venv
# with uv.
#
#   NN_X4DB=<the build's X43I_DATAPATH> scripts/review_env.sh [ENV_DIR]        default .venv-review (REVIEW_ENV for scripts/review_py.sh)
#
# KD03 is computed with jitr alone, at elm_predict's pinned revision (jitr v4, JAX core), which the review extra
# names; the core curation never imports it.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
ENV=${1:-$ROOT/.venv-review}
EXFOR_TOOLS=${EXFOR_TOOLS:-$ROOT/external/exfor_tools}
export X43I_DATAPATH="${NN_X4DB:?set NN_X4DB to the EXFOR database the data were built with}"
uv venv --python 3.13 "$ENV"
PY="$ENV/bin/python"
SETUPTOOLS_SCM_PRETEND_VERSION_FOR_EXFOR_TOOLS=${EXFOR_TOOLS_VERSION:-1.4.dev17+gdc1fbee1a} uv pip install --python "$PY" "$EXFOR_TOOLS"
uv pip install --python "$PY" --no-sources -e "$ROOT[review]" pytest
"$PY" -c "import jitr, nn_corpora; print('review env ok: jitr', jitr.__version__)"
