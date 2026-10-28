#!/usr/bin/env bash
# Run from anywhere; output goes to <repo>/out/ (git-ignored). PY=/path/to/python selects the interpreter.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
PY=${PY:-python}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 FI_PROVIDER=tcp
# Usage: bash run.sh [PE] [CHEM_CELLS]   (defaults: Pe 1e2, 100 chemistry cells; 900 steps)
PE=${1:-100}; NC=${2:-100}
mkdir -p out/cation_exchange_1d
exec $PY examples/cation_exchange_1d/run.py "$PE" "$NC" out/cation_exchange_1d/adap_Pe${PE}_c${NC}.npz
