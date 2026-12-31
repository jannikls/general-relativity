#!/bin/bash
set -euo pipefail
cd lean
sha256sum --strict -c ../src/lean.sha256 >/dev/null
export TMPDIR="$PWD" PATH=$HOME/.elan/bin:$PATH ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
math="${MATH_ROOT:?Set MATH_ROOT to a built mathlib project}"
export LEAN_PATH="$PWD"
for p in "$math"/.lake/packages/*/.lake/build/lib/lean;do LEAN_PATH="$LEAN_PATH:$p";done
date -u;lean --version
for f in Controls Reject;do
 cat >"$f.lean" <<'LEAN'
import PoleUnion
open Polar
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
def weak := lowRows[5]
def edge := lowRows[63]
def z := extraRows[0]
def t := extraRows[24]
def midBand := (RealSum.rows[0]).bands[3]
def highCell := Complete.ledger270[0]
LEAN
 field=2
 if test "$f" = Reject;then field=3;fi
 awk -F'|' -v k=$field 'NF!=3 {exit 1} {print "example : (" $k ") = true := by decide +kernel -- " $1}' changes.psv >>"$f.lean"
 sha256sum "$f.lean"
done
lean -j2 Controls.lean >controls.log 2>&1 || { cat controls.log; exit 1; }
test ! -s controls.log
echo CONTROL_OK
if lean -j2 Reject.lean >reject.log 2>&1;then exit 2;fi
cat reject.log
n=$(wc -l <changes.psv)
test "$n" -eq 44
test "$(grep -c 'error:' reject.log)" -eq "$n"
test "$(grep -cx "is false" reject.log)" -eq "$n"
for ((i=1;i<=n;i++)); do
 j=$((10+i))
 grep -Eq "^Reject.lean:$j:[[:digit:]]+: error: Tactic .decide. proved that the proposition" reject.log
 echo "rejected $i $(sed -n "${i}p" changes.psv | cut -d'|' -f1)"
done
if grep -Ei 'heartbeat|timeout|recursion depth|unknown identifier|kernel exception|sorryAx|warning:' reject.log; then exit 3;fi
date -u;echo "REJECTIONS_OK $n"
