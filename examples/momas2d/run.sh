#!/usr/bin/env bash
# Run from anywhere; output goes to <repo>/out/ (git-ignored). PY=/path/to/python selects the interpreter.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
PY=${PY:-python}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 FI_PROVIDER=tcp
# MoMaS Easy 2D, ADAP (chemistry grid 21kc x 10kc squares). Short run: kc=2, t_end=0.1 (dispersive regime).
# Paper-scale runs (hours to days): dispersive V6 uses --kc 10 --kb 1 --dt 0.0125 --end-time 10 --save-times 1 2.5 5 7.5
# --solves 8 --theta 0.6 --eligibility 1.0 --sing-radius 0.03 --sing-min-size 0.05;
# advective AV3 uses --kc 10 --kb 1 --regime advective --dt 0.05 --end-time 1000 --save-times 10 100 500 --solves 9
# --theta 0.6 --eligibility 0.5 --rebuild-every 2 --sing-radius 0.03 --sing-min-size 0.05 --checkpoint-every 100.
mkdir -p out/momas2d
if [ $# -eq 0 ]; then set -- --kc 2 --regime dispersive --dt 0.0125 --end-time 0.1 --save-times 0.1 --solves 3 --out out/momas2d/short.npz; fi
exec $PY examples/momas2d/run.py "$@"
