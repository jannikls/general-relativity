#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
P=${P:-python3}
"$P" --version
for entry in 'A/balls 256' 'A/balls 512' 'A/mode 256' 'A/mode 512' 'A/branch exact' 'A/branch 256' 'A/branch 512' A/symbolic B/bolts B/harmonic B/reduction B/witness B/break_fields; do
  read -r name arg <<<"$entry"
  echo ">>> baseline $entry"
  "$P" -B "${name%/*}/src/${name#*/}.py" ${arg:-}
done
for name in fields field_balls results radial; do
  echo ">>> independent $name"
  "$P" -B "independent/$name.py"
done
bash negative.sh
