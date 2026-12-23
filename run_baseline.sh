#!/usr/bin/env bash
# Run research_dock Phase-1 over a manifest of CASP targets, in parallel.
# Each target is an independent CPU-bound dock; we pin BLAS to 1 thread per
# process and fan out with xargs -P so the box isn't oversubscribed.
#
# Usage: ./run_baseline.sh [manifest] [n_parallel] [n_starts] [n_steps]
set -euo pipefail
cd "$(dirname "$0")"

MANIFEST="${1:-manifest_baseline.txt}"
NPAR="${2:-10}"
NSTARTS="${3:-24}"
NSTEPS="${4:-4000}"
LOGDIR="/tmp/research_baseline_logs"
mkdir -p "$LOGDIR"

echo "baseline: manifest=$MANIFEST parallel=$NPAR starts=$NSTARTS steps=$NSTEPS"
grep -vE '^\s*#|^\s*$' "$MANIFEST" \
  | xargs -P "$NPAR" -I{} sh -c '
      env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=. \
        python3 run_casp.py "$1" --n-starts '"$NSTARTS"' --n-steps '"$NSTEPS"' --seed 7 \
        > "'"$LOGDIR"'/$1.log" 2>&1 \
      && echo "done $1" || echo "FAIL $1"
    ' _ {}
echo "all targets finished; logs in $LOGDIR"
