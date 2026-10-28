#!/usr/bin/env bash
# Run from anywhere; output goes to <repo>/out/ (git-ignored). PY=/path/to/python selects the interpreter.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
PY=${PY:-python}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 FI_PROVIDER=tcp
# 2D calcite-dolomite front, ADAP (persistent core/halo mesh, DG1 history kept across mesh rebuilds (F2A), fast code path).
# Short run: STEPS=4 time steps of the 1920 in the full run (chemistry grid 200 x 200, Pe-dt/8 of the paper).
# Full run (hours): STEPS=1920 bash run.sh ; add RESUME=--resume to continue an interrupted run.
# EXTRA="--no-f2a" or EXTRA="--no-fast" select the plain history rebuild or the plain code path.
STEPS=${STEPS:-4}; OUT=out/front2d_calcite_dolomite; mkdir -p "$OUT"
exec $PY examples/front2d_calcite_dolomite/run.py --steps "$STEPS" --output-dir "$OUT" ${EXTRA:-} ${RESUME:---overwrite}
