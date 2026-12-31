#!/bin/bash
set -euo pipefail
out=${1:-proof-output}
mkdir "$out"
out=$(cd "$out" && pwd)
cp lean/*.lean "$out/"
cp scripts/lean.sh "$out/"
cd "$out"
for m in KerrCap SignedBounds KerrLift Window Finite Assembly Bridge Runs Axioms PrintRuns Control LedgerPositive Independent Reject LedgerNegative AssertValid;do
 bash lean.sh "$m" >"$m.log" 2>&1 || { tail -30 "$m.log" >&2;exit 1; }
 echo "$m" >&2
done
for m in LedgerNegative AssertValid;do
 for i in {4..9};do grep -qE "^$m.lean:$i:[0-9]+: error: Tactic .decide. proved" "$m.log";done
 test "$(grep -c 'is false' "$m.log")" = 6
done
