#!/usr/bin/env bash
# Test both cardinality guards on isolated copies.
set -euo pipefail
pkg=$1
for d in missing_one missing_mutant; do
 mkdir "$d"
 cp Bounds.lean Kerr.lean Trace.lean Reject.lean "$d/"
 (
 cd "$d"
 if test "$d" = missing_one; then
   sed -i '/^theorem higher_threshold /d' Kerr.lean
   defect='test 74 -eq 75'
 else
   sed -i '/-- T30$/d' Reject.lean
   defect='test 29 -eq 30'
 fi
 if bash -x ../check.sh "$pkg" > outcome 2>&1; then echo 'unexpected acceptance'; exit 1; fi
 tail -1 outcome | grep -F "$defect"
 echo "$d rejected by count"
 )
done
