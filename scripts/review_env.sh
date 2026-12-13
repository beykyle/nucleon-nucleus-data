#!/bin/bash
# Build the review environment (nn_corpora[review]: plots, dossiers, KD03 overlays) in a venv with uv.
#
#   NN_X4DB=<the build's X43I_DATAPATH> scripts/review_env.sh [ENV_DIR]        default .venv-review (REVIEW_ENV for scripts/review_py.sh)
#
# KD03 is computed as elm_predict computes it (rxmc ElasticXS / IntegratedXS .from_omp on jitr's KDUQ form at the
# Koning-Delaroche 2003 parameters), so jitr and rxmc are installed at elm_predict's pinned revisions
# (calibrations/elm_predict/env/pyproject.toml). rxmc is not on PyPI and needs jitr v4 (JAX core, untagged), so the
# two are installed here rather than through the extra; the core curation never imports either.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
ENV=${1:-$ROOT/.venv-review}
EXFOR_TOOLS=${EXFOR_TOOLS:-$ROOT/external/exfor_tools}
JITR_REV=c9308f55f40779eac33e21cd516f2fc5b0102a3f   # elm_predict env pin (jitr v4 + Fermi-energy fix)
RXMC_REV=ef283c9d1a73a490c8daccaa1bbf6fffe7b972b0   # elm_predict env pin (rxmc jitr-v4 branch)
export X43I_DATAPATH="${NN_X4DB:?set NN_X4DB to the EXFOR database the data were built with}"
uv venv --python 3.13 "$ENV"
PY="$ENV/bin/python"
SETUPTOOLS_SCM_PRETEND_VERSION_FOR_EXFOR_TOOLS=${EXFOR_TOOLS_VERSION:-1.4.dev17+gdc1fbee1a} uv pip install --python "$PY" "$EXFOR_TOOLS"
uv pip install --python "$PY" --no-sources -e "$ROOT[review]"
# rxmc@jitr-v4 asks for jitr>=4.0, which the untagged JAX-core build does not report: override it, as elm_predict does
OVR=$(mktemp)
echo "jitr @ git+ssh://git@github.com/beykyle/jitr.git@$JITR_REV" > "$OVR"
uv pip install --python "$PY" --overrides "$OVR" \
  "jitr @ git+ssh://git@github.com/beykyle/jitr.git@$JITR_REV" \
  "rxmc @ git+ssh://git@github.com/beykyle/rxmc.git@$RXMC_REV" pytest
rm -f "$OVR"
"$PY" -c "import jitr, rxmc, nn_corpora; print('review env ok:', jitr.__version__, rxmc.__file__)"
