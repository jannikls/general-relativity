#!/usr/bin/env bash
# Run only on the Lean worker in a new scratch directory.
set -eu
export PATH="$HOME/.elan/bin:$PATH"
export LEAN_PATH="$PWD"
for path in "${MATHLIB_PROJECT:?Set MATHLIB_PROJECT to the Lake project root}"/.lake/packages/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$path"
done
lean --version | grep 'version 4.37.1,'
if grep -nE '\b(sorryAx|sorry|admit|axiom|unsafe|native_decide)\b' Kasner.lean; then exit 1; fi
lean -j 1 -o Kasner.olean Kasner.lean
awk 'BEGIN {print "import Kasner"} /^theorem / {print "#print axioms Weyl24." $2}' Kasner.lean > Names.lean
lean -j 1 Names.lean > axioms.log
cat axioms.log
awk -F"'" 'NR==FNR{if(/^theorem /){split($0,a," "); names["Weyl24." a[2]]++}next}
  {if(NF!=3 || $1!="" || names[$2]!=1 || $3!=" depends on axioms: [propext, Classical.choice, Quot.sound]")exit 1
   delete names[$2]; seen++}
  END{if(seen!=77 || length(names))exit 1}' Kasner.lean axioms.log
n=$(grep -c '^theorem ' Kasner.lean)
test "$n" -eq 77
test "$(grep -c 'Weyl24\.' axioms.log)" -eq "$n"
if grep -E 'sorryAx|error:|admit' axioms.log; then exit 1; fi
echo "BASELINE $n theorems PASS"
# Change only mathematical claims. Retain the original proofs.
sed -e '/^theorem tangentSum /s/u\^2-1/u^2-2/' \
    -e '/^theorem eCube /,+1s/=3\*a/=4*a/' \
    -e '/^theorem cubicInvariant /,+1s/-16\*/-15*/' \
    -e '/^theorem quadraticInvariant /s/16\*z/17*z/' \
    -e '/^theorem quarticInvariant /s/(16\*z)/(15*z)/' \
    -e '/^theorem cubicMoment /,+2s/=32\*z/=31*z/' \
    -e '/^theorem quarticMoment /,+2s/=1536\*/=1535*/' \
    -e '/^theorem cubicLapse /s/(32\*z)/(33*z)/' \
    -e '/^theorem quarticLapse /s/1536/1537/' \
    -e '/^theorem cubicExpansion /s/expansion 4/expansion 5/' \
    -e '/^theorem quarticExpansion /s/expansion 6/expansion 7/' \
    -e '/^theorem radial /s/-2\*rho/-3*rho/' \
    -e '/^theorem angularRatio /s/-32\*/-31*/' \
    -e '/^theorem singleWall /s/4\*m/5*m/' \
    -e '/^theorem electricWall /s/x\^4\/6/x^4\/7/' \
    -e '/^theorem pureCubicWall /,+1s/-4\*x/-5*x/' \
    -e '/^theorem pureQuarticWall /s/16\*x/15*x/' \
    -e '/^theorem grReflectionSum /,+1s/1+2\*a/1+3*a/' \
    -e '/^theorem angularCubic /,+1s/24\*B/25*B/' \
    -e '/^theorem angularQuartic /,+1s/-256\*B/-255*B/' Kasner.lean > Mutants.lean
diff -u Kasner.lean Mutants.lean > mutations.diff || test $? -eq 1
if lean -j 1 Mutants.lean > rejected.log 2>&1; then exit 1; fi
awk '
  FILENAME=="Kasner.lean" {orig[FNR]=$0; next}
  FILENAME=="Mutants.lean" {
    if ($1=="theorem") th=$2
    at[FNR]=th
    if (orig[FNR]!=$0) {changed[th]=1; print "mutant", th, "line",FNR}
    next
  }
  /^Mutants.lean:[0-9]+:[0-9]+: error:/ {
    split($0,a,":"); failed[at[a[2]]]=1
  }
  END {
    for(t in changed) {n++; if(!(t in failed)) {print "MISSING",t; exit 1}}
    for(t in failed) if(!(t in changed)) {print "UNEXPECTED",t; exit 1}
    if(n!=20) exit 1
    print n, "distinct altered claims rejected by Lean"
  }' Kasner.lean Mutants.lean rejected.log
if grep -Ei 'timeout|heartbeat|unknown identifier|unexpected token|failed to synthesize' rejected.log; then exit 1; fi
echo PASS
