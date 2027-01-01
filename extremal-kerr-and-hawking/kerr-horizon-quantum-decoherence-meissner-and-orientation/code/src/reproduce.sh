#!/usr/bin/env bash
# Run in a disposable copy of the archive root.
set -euo pipefail
py=$1
export PYTHONDONTWRITEBYTECODE=1
(cd evidence && "$py" -B -OO ../src/compare.py)
for bits in 256 512; do
  for mode in "" "-O" "-OO"; do
    "$py" -B $mode src/poles.py "$bits"
  done
  "$py" -B -OO src/newsum.py "$bits"
done
"$py" -B src/negative.py
echo 'PASS verification suite'
