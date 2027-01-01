#!/bin/bash
# Run from the extracted package root with the library search path set.
set -euo pipefail
export LC_ALL=C.UTF-8
L=$(command -v "${LEAN:-lean}")
: "${LEAN_PATH:?set the library search path for Mathlib}"
root=$PWD
d=$(mktemp -d)
trap 'cd /; rm -rf -- "$d"; test ! -e "$d"' EXIT
cp lean/{Rigidity.lean,split.awk} "$d/"
cd "$d"
"$L" --version | grep 'version 4\.37\.1,.*6be762c4573d467cf3159beda61a8e74cc269a36'
sha256sum Rigidity.lean
! grep -nE '\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|implemented_by)\b' Rigidity.lean || exit 13
awk '/^theorem /{print $2}' Rigidity.lean >decl
test "$(sort -u decl | wc -l)" = 148
test "$(wc -l < decl)" = 148
cp Rigidity.lean Rebuilt.lean
sed 's/^/#print axioms Rigidity./' decl >>Rebuilt.lean
awk -f split.awk Rigidity.lean >list
cut -d' ' -f1 list >mutants
test "$(sort -u mutants | wc -l)" = 42
for kind in Rebuilt Counter; do
 if [[ $kind = Rebuilt ]]; then ns=Rigidity; names=decl; else ns=Test; names=mutants; fi
 timeout 300 "$L" -j2 -o "$kind.olean" "$kind.lean" | tee out
 diff -u "$names" <(sed -nE "s/^'$ns\\.([[:alnum:]_]+)' .*/\\1/p" out)
 if grep -Ev "^'$ns\\.[[:alnum:]_]+' (does not depend on any axioms|depends on axioms: \\[(propext|Classical\\.choice|Quot\\.sound)(, (propext|Classical\\.choice|Quot\\.sound))*\\])$" out; then exit 10; fi
 echo "$kind VALID $(wc -l <out)"
done
reject() {
 rc=0; timeout 240 "$L" -j2 "$1.lean" >err 2>&1 || rc=$?
 echo "REJECTION $1 exit=$rc"
 cat err
 test "$rc" = 1
 grep -E '^.*: error' err >diagnostics
 if grep -Ev "^$1\\.lean:[0-9]+:[0-9]+: error: (omega could not prove the goal:|linarith failed to find a contradiction|unsolved goals|ring failed, ring expressions not equal)$" diagnostics; then exit 11; fi
}
reject Batch
awk 'NR==FNR{lo[NR]=$2;hi[NR]=$3;next}{split($1,f,":"); if(f[2]+0<lo[FNR] || f[2]+0>hi[FNR])exit 1}END{if(FNR!=42)exit 2}' list diagnostics
echo "BATCH VALID 42"
while read -r name lo hi; do
 reject "$name"
 test "$(wc -l <diagnostics)" = 1
 awk -F: -v last="$((hi-lo+4))" '$2+0<4||$2+0>last{exit 3}' diagnostics
 echo "INDIVIDUAL VALID $name"
done <list
echo "LEAN COMPLETE"
