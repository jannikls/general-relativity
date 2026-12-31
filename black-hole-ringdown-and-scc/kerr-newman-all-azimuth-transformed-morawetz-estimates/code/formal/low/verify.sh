#!/bin/bash
set -eu
awk -f generate.awk edits.tsv Certificate.lean
mv Witness.lean Counterexamples.lean
cat Certificate.lean queries > Audit.lean
bash check.sh Audit.lean > audit.log 2>&1
test "$(grep -c -E 'depends on axioms|does not depend on any axioms' audit.log)" -eq "$(grep -c '^theorem ' Certificate.lean)"
test "$(grep -c '^theorem ' Certificate.lean)" -eq 105
awk '/^theorem /{print "\047KN." $2 "\047 depends on axioms: [propext, Classical.choice, Quot.sound]"}' Certificate.lean > required
tail -n +3 audit.log > actual
diff -u required actual
bash check.sh Counterexamples.lean > counterexamples.log 2>&1
test "$(grep -c '^theorem ' Counterexamples.lean)" -eq 34
if grep -E 'sorryAx|warning:|error:' audit.log counterexamples.log; then exit 7; fi
if bash check.sh Mutated.lean > mutations.log 2>&1; then exit 6; fi
awk '/^theorem /{print NR,$2}' Mutated.lean > expected
awk -F: '/^Mutated.lean:.*error: unsolved goals/{print $2}' mutations.log > errors
diff -u <(cut -d' ' -f1 expected) errors
test "$(grep -c 'error:' mutations.log)" -eq 34
echo "positive theorems $(grep -c '^theorem ' Certificate.lean)"
echo "checked counterexamples $(grep -c '^theorem ' Counterexamples.lean)"
echo "live rejections $(wc -l < errors)"
sha256sum Certificate.lean Mutated.lean Counterexamples.lean
echo PASS
