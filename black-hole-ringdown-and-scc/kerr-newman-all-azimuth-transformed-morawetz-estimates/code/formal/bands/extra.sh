set -euo pipefail
source env.sh
lean -j4 -o Bands.olean Bands.lean
lean -j4 Witnesses.lean
if lean -j4 Variants.lean >messages 2>&1;then exit 10;else test $? = 1;fi
cat messages
test "$(grep -c 'error:' messages)" = 4
test "$(grep -c 'error: unsolved goals' messages)" = 4
echo PASS four parametric failures with witnesses and normalized drift budget
mkdir invalid; cp *.lean *.sh edits.tsv invalid/; cd invalid
# Truncate all three files consistently. An exact test should fail.
sed -i '50d' Disproofs.lean Mutants.lean
sed -i '$d' edits.tsv
if bash verify.sh;then
 exit 8
 true
else
 echo 'rejected truncated suite'
 true
fi
cd ..
source env.sh
lean -j4 Extra.lean
if lean -j4 Refute.lean >wrong 2>&1;then exit 9;else test $? = 1;fi
cat wrong
test "$(grep -c 'error: unsolved goals' wrong)" = 6
test "$(grep -c '⊢ False' wrong)" = 6
# Prove matched negations directly and check all witness dependencies separately
sed -E 's/^example : (.+) := by norm_num$/example : ¬ (\1) := by norm_num/' Refute.lean > TrueClaims.lean
lean -j4 TrueClaims.lean
cp Disproofs.lean Full.lean
awk '/^theorem / {print "#print axioms Disproofs."$2}' Disproofs.lean >>Full.lean
lean -j4 Full.lean >dependencies
cat dependencies
test "$(grep -Fc 'depends on axioms: [propext, Classical.choice, Quot.sound]' dependencies)" = 48
echo PASS extra Lean checks
