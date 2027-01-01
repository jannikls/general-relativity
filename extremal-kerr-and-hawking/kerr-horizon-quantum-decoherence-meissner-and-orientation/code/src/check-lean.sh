#!/usr/bin/env bash
# Use prebuilt library objects and a fresh working directory.
set -euo pipefail
pkg="${MATHLIB_PKGS:?set path to packages}"
tool="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin/lean"
export LEAN_PATH="$PWD"
for lib in "$pkg"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$lib"; done
"$tool" --version | grep 'version 4.37.1,'
git -C "$pkg/mathlib" rev-parse HEAD | grep -Fx 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
if grep -En '(^|[^a-zA-Z])(sorry|admit|axiom|unsafe|native_decide)([^a-zA-Z]|$)' Cert.lean; then exit 1; fi
n=$(grep -c '^theorem ' Cert.lean)
test "$n" -eq 80
echo "theorems $n"
cp Cert.lean Verified.lean
awk '/^theorem / { print "#print axioms Kerr."$2 }' Cert.lean >> Verified.lean
"$tool" -j4 -o Verified.olean Verified.lean > proof.log 2>&1 || { cat proof.log; exit 1; }
cat proof.log
test "$(grep -c 'depends on axioms\|does not depend on any axioms' proof.log)" = "$n"
if grep 'depends on axioms' proof.log | grep -vE '\[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]$'; then exit 1; fi
echo 'AXIOMS PASS'
for kind in Positive Negative; do
  awk -F'|' -v kind="$kind" 'BEGIN{print "import Verified\nopen Kerr Real Filter Topology"}
    {stmt=$2; r=kind=="Positive"?$3:$4; if (!sub(/@/,r,stmt)) stmt=stmt" = "r;
     print "example "stmt" := by "$5}' mutants.psv > "$kind.lean"
done
"$tool" -j4 Positive.lean
echo "POSITIVE CONTROLS PASS"
if "$tool" -j4 Negative.lean > rejection.log 2>&1; then echo 'Mutant escaped'; exit 2; fi
cat rejection.log
i=2
while IFS='|' read -r label statement expected changed tactic; do
  i=$((i+1))
  grep -Eq "^Negative.lean:$i:[0-9]+: error: (unsolved goals|Type mismatch|type mismatch)" rejection.log || exit 3
  echo "REJECTED $label"
done < mutants.psv
test "$i" -eq 30
test "$(grep -c 'error' rejection.log)" -eq "$((i-2))"
echo 'MUTATIONS PASS'

test "$(grep -c '^example ' Positive.lean)" -eq 28
test "$(grep -c '^example ' Negative.lean)" -eq 28
test "$(grep -c '⊢ False' rejection.log)" -eq 26
test "$(grep -ic 'error: type mismatch' rejection.log)" -eq 2
awk '/^theorem / {print "Kerr."$2}' Cert.lean > wanted
sed -n "s/^'\(Kerr\.[^']*\)' .*axioms.*/\1/p" proof.log > got
test "$(sort -u wanted | wc -l)" -eq 80
diff -u wanted got
test "$(grep -Fc '[propext, Classical.choice, Quot.sound]' proof.log)" -eq 80
printf '%s\n' 'PASS 80 distinct named theorems, 80 dependencies, 28 controls, 28 rejections'
