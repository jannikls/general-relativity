#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp Erasure.lean "$d/"
cd "$d"
(
set -eu
sha256sum Erasure.lean
export TMPDIR="$PWD"
lean=${LEAN_BIN:-lean}
"$lean" --version | grep -q 'version 4.37.1,'
"$lean" --version
"$lean" -j2 -o Erasure.olean Erasure.lean
echo "base PASS"
reject(){
 sed "$2" Erasure.lean > "$1.lean"
 ! cmp -s Erasure.lean "$1.lean" || exit 12
 diff -u Erasure.lean "$1.lean" || true
 if "$lean" -j2 "$1.lean" > "$1.log" 2>&1; then echo "mutation survived";exit 11;fi
 grep 'error:' "$1.log"
 grep -v 'depends on axioms' "$1.log" | head -18
 echo "rejected $1"
}
reject Charge 's/N t - c \* G t = N s/N t + c * G t = N s/'
reject Redshift 's/≤ 2\*(p\^2+q\^2)\/a\^2/≤ 2*(p^2+q^2)\/a^3/'
reject Initial 's/q + c\*(Ge-Gi)/q + c*(Ge+Gi)/'
reject Nonlinear 's/24\*(n-m)\*x\*y := by ring/23*(n-m)*x*y := by ring/'
reject Bound 's/≤ 544\*J\/a\^2 := by/≤ 200*J\/a^2 := by/'
date -u
reject Onset 's/0 - (A\*b\/a)\^2/0 + (A*b\/a)^2/'
reject Constant 's/N t - c \* G t - z \* W t/N t - c * G t + z * W t/'
reject Factor 's/(2 \* k \* d x \* (e - k \^ 2 \* b x))/(3 * k * d x * (e - k ^ 2 * b x))/'
) | tee output
sed '/base PASS/q' output >base
test "$(grep -Fc '[propext, Classical.choice, Quot.sound]' base)" = 16
! grep -E 'sorry|warning|error' base || exit 17
test "$(grep -c '^rejected ' output)" = 8
for n in Charge Redshift Initial Nonlinear Bound Onset Constant Factor; do
  grep -qE "^$n.lean:[0-9]+:[0-9]+: error:" "$n.log"
done
test -s Erasure.olean
echo "verified 16 base axiom reports, 8 rejected"

