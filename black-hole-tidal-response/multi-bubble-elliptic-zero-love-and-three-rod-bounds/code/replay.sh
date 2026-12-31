#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
py=${PYTHON:-python3}
label=${1:-new}
[[ "$label" =~ ^[a-zA-Z0-9]+$ ]]
mkdir -p logs
"$py" -c 'import flint; print(flint.__version__); raise SystemExit(flint.__version__!="0.9.0")'
for bits in 256 512; do
  "$py" "${JETS:-jets.py}" "$bits"
done > "logs/arb-$label.log"
for bits in 256 512; do
  "$py" breaker.py "$bits"
done > "logs/breaker-$label.log"
