#!/usr/bin/env bash
# Run from anywhere; output goes to <repo>/out/ (git-ignored). PY=/path/to/python selects the interpreter.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
PY=${PY:-python}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 FI_PROVIDER=tcp
# Short run: STEPS=20 macro steps. For a physical horizon use YEARS=10.
# Needs ASRTM_CASE4_DATA (folder with phreeqc_database.txt and initial_solutions.phrq).
STEPS=${STEPS:-20}; OUT=out/case4_porosity; mkdir -p "$OUT"
HORIZON=(--steps "$STEPS"); [ -n "${YEARS:-}" ] && HORIZON=(--years "$YEARS")
exec $PY examples/case4_porosity/run.py --cells 80 "${HORIZON[@]}" --output-dir "$OUT"
