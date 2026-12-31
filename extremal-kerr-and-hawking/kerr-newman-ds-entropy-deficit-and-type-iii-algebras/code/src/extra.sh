#!/bin/bash
set -euo pipefail
out=$1
bash lean.sh --version | grep 'version 4.37.1,' > "$out/extra.log"
git -C "$MATHLIB_PACKAGES/mathlib" rev-parse HEAD >> "$out/extra.log"
python3 extra.py "$out"
bash lean.sh Baseline.lean >> "$out/extra.log"
echo "Independent controls accepted" >> "$out/extra.log"
rc=0
bash lean.sh Fault.lean > "$out/extra.errors" 2>&1 || rc=$?
test "$rc" = 1
python3 extra.py "$out" verify >> "$out/extra.log"
