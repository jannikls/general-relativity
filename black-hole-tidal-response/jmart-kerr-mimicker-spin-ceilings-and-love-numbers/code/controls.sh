#!/usr/bin/env bash
set -euo pipefail
mkdir -p results
for f in */src/*.py; do
 for mode in -O -OO env; do
   rc=0
   if [[ $mode = env ]]; then PYTHONOPTIMIZE=1 python3 -B "$f" > temp 2>&1 || rc=$?
   else python3 -B "$mode" "$f" > temp 2>&1 || rc=$?; fi
   test "$rc" = 1; grep -q '^Verification requires assertions' temp
   echo "$f $mode refused"
 done
done
if python3 -Bu lift/src/check.py; then exit 1; fi
(cd tides/lean; mkdir generated; cp Cert.lean generated; cd generated; python3 -Bu ../../src/breaker.py prepare; for f in Audit.lean Mutations.lean changes.tsv; do cmp "$f" "../$f"; done)
echo COMPLETE
