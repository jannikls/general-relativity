#!/bin/bash
set -eu
out=$PWD/output; mkdir -p "$out"
cd phase/formal
bash mutations.sh >mut.txt
bash lean.sh Scalar.lean >scalar-lean.log
cp base.log broken.log mut.txt scalar-lean.log spans "$out"
sed -e 's/5\/36\*c\^2/7\/36*c^2/' -e 's/u\^4\/180/u^4\/181/' Cone.lean >Independent.lean
diff Cone.lean Independent.lean >"$out/phase.diff" || :
if bash lean.sh Independent.lean >"$out/p-negative.log" 2>&1; then exit 13; fi
cd ../../cone/lean
bash check.sh A B >"$out/lean-AB.log" 2>&1
for unit in Matching Roots Bounds; do bash check.sh "$unit" >"$out/lean-$unit.log" 2>&1; done
bash check.sh Controls >"$out/controls.log" 2>&1
rc=0
bash check.sh Mutants >"$out/mutants.log" 2>&1 || rc=$?
echo "exited $rc" >>"$out/mutants.log"
test "$rc" = 1
sed -e 's/3 < n := by/4 < n := by/' -e 's/= -23\/62370/= -23\/62371/' Roots.lean >Independent.lean
diff Roots.lean Independent.lean >"$out/cone.diff" || :
if bash check.sh Independent >"$out/c-negative.log" 2>&1; then exit 14; fi
grep -H 'error' "$out"/*negative.log
cp ../../independent/Bridge.lean ../../phase/formal/Cone.lean .
bash check.sh Cone Bridge >"$out/bridge.log"
