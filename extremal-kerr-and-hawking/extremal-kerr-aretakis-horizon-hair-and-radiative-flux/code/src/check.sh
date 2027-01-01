#!/usr/bin/env bash
# Run in a new scratch directory. No lake writes.
set -euo pipefail
export PATH="$HOME/.elan/bin:$PATH"
: " mathlib package parent required "
pkgdir=$1
export LEAN_PATH="$PWD:$(printf '%s\n' "$pkgdir"/*/.lake/build/lib/lean | paste -sd: -)"
lean4() { lean +leanprover/lean4:v4.37.1 -j4 "$@"; }
export LC_ALL=C
revision=$(git -C "$pkgdir/mathlib" rev-parse HEAD)
echo "Mathlib $revision"
test "$revision" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
lean4 --version | grep 'version 4.37.1,'
if grep -nE '\b(sorry|admit|axiom|unsafe|native_decide|set_option[[:space:]]+debug)\b' Bounds.lean Kerr.lean Trace.lean; then exit 1; fi
printf 'import Bounds\nimport Kerr\nimport Trace\n' > Audit.lean
for m in Bounds Kerr Trace; do
  lean4 -o "$m.olean" "$m.lean"
  awk '/^namespace /{ns=$2} /^theorem /{print "#print axioms " ns "." $2}' "$m.lean" >> Audit.lean
done
lean4 Audit.lean | tee axioms.txt
n=$(grep -c '^#print axioms ' Audit.lean)
test "$n" -eq 75
test "$(sort -u Audit.lean | grep -c '^#print axioms ')" -eq 75
test "$(grep -Ec "^'[^']+' depends on axioms: \\[(propext|propext, Classical.choice, Quot.sound)\\]$" axioms.txt)" -eq 75
test "$(grep -c 'axioms' axioms.txt)" -eq "$n"
sed -n 's/^.*depends on axioms: \[\(.*\)\]$/\1/p' axioms.txt | tr ',' '\n' | sed 's/ //g' | sort -u > used.txt
cat used.txt
if grep -Ev '^(propext|Classical.choice|Quot.sound)$' used.txt; then exit 1; fi
if grep -q 'sorryAx' axioms.txt; then exit 1; fi
awk '/^#print axioms /{print $3}' Audit.lean > requested
cut -d"'" -f2 axioms.txt > reported
diff -u requested reported
test "$(grep -c '^Kerr[.]' reported)" -eq 54
test "$(grep -c '^Hair[.]' reported)" -eq 13
test "$(grep -c '^Trace[.]' reported)" -eq 8
test "$(grep -Fc '[propext, Classical.choice, Quot.sound]' axioms.txt)" -eq 74
grep -Fxq "'Kerr.factors' depends on axioms: [propext]" axioms.txt
echo '54 Kerr + 13 Hair + 8 Trace, 74 triple + 1 propext'
echo "KERNEL PASS $n declarations"
sed -E '
/-- T01/s/100801/100800/
/-- T02/s/2\^5/2^6/
/-- T03/s/50400/100800/
/-- T04/s/100799/100800/
/-- T05/s/3\^13/3^14/
/-- T06/s/64\*/128*/
/-- T07/s/= 15/= -15/
/-- T08/s/-15\/4/-15\/2/
/-- T09/s/= 1 :=/= 128\/2187 :=/
/-- T10/s/1\/64/1\/128/
/-- T11/s/139/140/
/-- T12/s/36\/8/36\/7/
/-- T13/s/158544691201/158544691200/
/-- T14/s/15854469120 /158544691200 /
/-- T15/s/44801/44800/
/-- T16/s/= 1 :=/= 2 :=/
/-- T17/s/= 2 :=/= 4 :=/
/-- T18/s/= 2\^2/= 2^3/
/-- T19/s/4\^2/4/
/-- T20/s/= 0 :=/= 1 :=/
/-- T21/s/≥ 0/≤ 0/
/-- T22/s/> 0/= 0/
/-- T23/s/= 1 :=/= 0 :=/
/-- T24/s/20496/24816/
/-- T25/s/= 1 :=/= 0 :=/
/-- T26/s/0 < Q/0 ≤ Q/
/-- T27/s/100801/100800/
/-- T28/s@2\*m\^2/r :=@2*m^2/r + 2*m :=@
/-- T29/s/d\^6/d^7/
/-- T30/s/\)\^6/) ^7/
' Reject.lean > Control.lean
lean4 Control.lean
echo "CONTROL PASS"
if lean4 Reject.lean > rejected.txt 2>&1; then echo 'mutations accepted'; exit 1; fi
cat rejected.txt
if grep -Ei 'unknown identifier|unexpected token|unknown constant|invalid field|timeout|failed to synthesize|maximum recursion|declaration uses' rejected.txt; then exit 1; fi
awk '/-- T[0-9][0-9]$/{print NR}' Reject.lean > expected.txt
grep -E '^Reject.lean:[0-9]+:[0-9]+: error' rejected.txt | cut -d: -f2 | sort -nu > actual.txt
test "$(wc -l < expected.txt)" -eq 30
awk '/-- T[0-9][0-9]$/{n++; if ($NF!=sprintf("T%02d",n)) exit 1}' Reject.lean
diff -u expected.txt actual.txt
echo "REJECTED $(wc -l < actual.txt) distinct mutant lines"


test "$(grep -c ': error:' rejected.txt)" -eq 30
test "$(grep -c ': error: unsolved goals' rejected.txt)" -eq 24
test "$(grep -c ': error: Type mismatch' rejected.txt)" -eq 6
echo "24 unsolved goals + 6 type mismatches"
