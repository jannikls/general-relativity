#!/usr/bin/env bash
# Start from an extracted verification directory.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
cd src
for level in 1 2; do
  flag=-O
  if [[ $level == 2 ]]; then flag=-OO; fi
  for mod in geometry check obstruction shock strings; do
    rc=0
    python -B "$flag" "$mod.py" >"refusal-$mod-$level.log" 2>&1 || rc=$?
    test "$rc" = 1
    grep -q '^Verification requires assertions' "refusal-$mod-$level.log"
    echo "$mod $flag refused"
  done
  rc=0
  PYTHONOPTIMIZE=$level bash suite.sh >"refusal-suite-$level.log" 2>&1 || rc=$?
  test "$rc" = 1
  grep -q '^Verification requires assertions' "refusal-suite-$level.log"
  if grep -q 'PASS' "refusal-suite-$level.log"; then exit 9; fi
  echo "suite PYTHONOPTIMIZE=$level refused"
done
