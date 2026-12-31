#!/usr/bin/env bash
# Run in a fresh copy with MATHLIB_PACKAGES set to the packages directory.
set -eu
export PATH="$HOME/.elan/bin:$PATH" ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
export LEAN_PATH="$PWD"
for d in "${MATHLIB_PACKAGES:?set package root}"/*/.lake/build/lib/lean; do
    export LEAN_PATH="$d:$LEAN_PATH"
done
lean --version | tee build.log
grep -q 'version 4.37.1,' build.log
printf 'import Spectrum\nimport Boundary\nimport HalfLine\n' > Axioms.lean
for m in Source Angular Regular Limits Spectrum HalfLine Boundary; do
  echo "checking $m" >> build.log
  lean -j4 -o "$m.olean" "$m.lean" >> build.log
  ns=$(awk '/^namespace /{print $2;exit}' "$m.lean")
  awk -v ns="$ns" '/^theorem /{print "#print axioms " ns "." $2}' "$m.lean" >> Axioms.lean
done
lean -j4 Axioms.lean > axioms.log
if grep -Ev "depends on axioms: \[(propext|Classical.choice|Quot.sound|, )+\]|does not depend on any axioms" axioms.log; then exit 2; fi
test "$(grep -c '^#print axioms' Axioms.lean)" = "$(wc -l < axioms.log)"
lean -j4 --json Controls.lean > controls.log
status=0
lean -j4 --json Mutants.lean > mutants.log || status=$?
test "$status" = 1
printf 'all positive builds passed\ncontrols exit 0\nmutants exit %d\n' "$status" >> build.log
wc -l axioms.log mutants.log controls.log
test "$(wc -l < axioms.log)" = 127
lean -j4 --json RGood.lean > RGood.log
status=0
lean -j4 --json RBad.lean > RBad.log || status=$?
test "$status" = 1
lean -j4 Witness.lean > witness.log
test ! -s RGood.log
test ! -s controls.log
test "$(grep -c '"severity":"error"' mutants.log)" = 40
test "$(grep -c '"severity":"error"' RBad.log)" = 14
