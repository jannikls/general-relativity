#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
py=python3
out=$(mktemp -d)
trap 'rm -rf -- "$out"' EXIT
tar cf "$out/clean.tar" .
cd "$out"
mkdir release
tar xf clean.tar -C release
cd release
mkdir ../p ../c
cp phase/src/*.py phase/evidence/* ../p/
cp cone/src/* cone/lean/* cone/evidence/* cone/latitude.svg ../c/
(cd ../c; "$py" -O mutations.py check >"$out/mutation-audit.log")
echo corrupted >>README.md
tar cf ../broken.tar .
cd ..
reject(){
 if "$@" >"$out/bad.log" 2>&1;then echo 'accepted bad data';exit 2;fi
 grep -q AssertionError "$out/bad.log"
}
for f in -B -O;do
 "$py" "$f" release/phase/src/seal.py --verify <clean.tar
 reject "$py" "$f" release/phase/src/seal.py --verify <broken.tar
 (cd p
 "$py" "$f" compare.py >/dev/null
 cp mut.txt save; echo 'error: unsolved goals' >>mut.txt; reject "$py" "$f" compare.py; mv save mut.txt
 )
 (cd c
 cp "$out/mutation-audit.log" .
 "$py" "$f" verify.py >/dev/null; "$py" "$f" mutations.py check >/dev/null
 cp lean-AB.log save; echo 'error: sorryAx' >>lean-AB.log; reject "$py" "$f" verify.py; mv save lean-AB.log
 cp mutants.log save; sed -i '/exited 1/d' mutants.log; reject "$py" "$f" mutations.py check;mv save mutants.log
 )
 echo "$f clean and four corruption tests passed"
done
(cd p
for f in grid-*.txt; do sed -i '/^512 eq .98 .1989 /s/C=.* acc=/C=garbage acc=/' "$f"; done
if "$py" -O compare.py >"$out/bad512.txt" 2>&1; then exit 13;fi
echo 'Malformed 512 partner rejected'
)
(cd c
cp Bounds.lean orig
sed -i '/theorem avg_lambda55 /,/^$/s/688485361807300/688485361807301/g' Bounds.lean
if "$py" -O verify.py >"$out/badbound.txt" 2>&1; then exit 18; fi
grep -q 'lo}/10' "$out/badbound.txt"
mv orig Bounds.lean
echo 'Altered mean bracket rejected'
sed -i '/  cones.py$/s/^[a-f0-9]*/00000000/' arm.log
if "$py" -O verify.py >"$out/badhash.txt" 2>&1; then exit 14;fi
echo 'Wrong source hash rejected'
sed -i 's/2\*e\*e\*p/0*e*e*p/' iwp.py
if "$py" -O iwp.py >"$out/badtwist.txt" 2>&1; then exit 15;fi
grep AssertionError "$out/badtwist.txt" |tail -1
sed -i 's/Q(-113,3780)/Q(-112,3780)/' cones.py
if "$py" -O cones.py >"$out/badcoeff.txt" 2>&1; then exit 16;fi
grep AssertionError "$out/badcoeff.txt" |tail -1
)
