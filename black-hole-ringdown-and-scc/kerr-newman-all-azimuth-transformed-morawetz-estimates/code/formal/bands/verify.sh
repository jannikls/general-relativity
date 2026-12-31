#!/bin/bash
set -euo pipefail
source env.sh
sha256sum Bands.lean Mutants.lean Axioms.lean Disproofs.lean edits.tsv env.sh verify.sh
if grep -nE '\b(axiom|admit|sorry|unsafe)\b' Bands.lean Disproofs.lean; then exit 2; fi
n=$(grep -c '^theorem ' Bands.lean)
m=$(wc -l <edits.tsv)
test "$n" -eq 128
test "$m" -eq 48
[[ "$(lean --version)" == "Lean (version 4.37.1,"* ]]
test "$(git -C "$root/.lake/packages/mathlib" rev-parse HEAD)" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
cut -f2 edits.tsv > required.names
test "$(sort -u required.names | wc -l)" -eq "$m"
for suite in Disproofs Mutants; do
  awk '/^theorem / {print $2}' "$suite.lean" > suite.names
  diff -u required.names suite.names
done
lean -j4 -o Bands.olean Bands.lean >positive.log 2>&1
test ! -s positive.log
lean -j4 Axioms.lean >axioms.log 2>&1
test "$(grep -c 'depends on axioms:' axioms.log)" -eq "$n"
test "$(grep -Fc 'depends on axioms: [propext, Classical.choice, Quot.sound]' axioms.log)" -eq "$n"
awk '/^theorem / {print "KN."$2}' Bands.lean > wanted.names
cut -d"'" -f2 axioms.log > actual.names
diff -u wanted.names actual.names
lean -j4 Disproofs.lean >disproofs.log 2>&1
test ! -s disproofs.log
test "$(grep -c '^theorem ' Disproofs.lean)" -eq "$m"
if lean -j4 Mutants.lean >negative.log 2>&1; then echo 'Mutants unexpectedly succeeded'; exit 3; else status=$?; fi
test "$status" -eq 1
test "$(grep -c 'error:' negative.log)" -eq "$m"
cut -f1 edits.tsv > expected
sed -nE 's/^Mutants.lean:([0-9]+):[0-9]+: error: unsolved goals.*/\1/p' negative.log | sort -n > actual
diff -u expected actual
echo "$n theorem checks, $m closed disproofs, $m live rejections on expected lines"
echo PASS
