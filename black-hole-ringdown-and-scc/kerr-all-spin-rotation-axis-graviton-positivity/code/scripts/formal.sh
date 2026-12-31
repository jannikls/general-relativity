set -euo pipefail
cd lean
source config.sh
lean --version | grep -F 'version 4.37.1,'
if grep -nE '\b(sorry|admit|axiom|native_decide|unsafe)\b' *.lean; then exit 1; fi
cp AllAxioms.lean pristine
bash inherit.sh > ../results/inherit.log
lean -j4 Third.lean > ../results/third.log
bash test.sh | tee ../results/test.log
cmp pristine AllAxioms.lean
cp axioms.log baseline.log rejections.log locations.txt Mutants.lean Baseline.lean ../results/
grep -qx 'PASS 42 mutations' ../results/test.log
test "$(wc -l <axioms.log)" = 123
grep LatitudeCover.allLatitudes ../results/inherit.log
for f in ../results/{inherit,third,axioms}.log; do
 if grep -E 'sorry|error:|warning:' "$f"; then exit 2; fi
 if grep 'depends on axioms:' "$f" | grep -Ev 'depends on axioms: \[(propext|Classical.choice|Quot.sound|, )+\]$'; then exit 3; fi
done
# Independent negative tests. Change real data in closed terms. Pair each with a fresh control.
for which in Good Bad; do
 {
 echo 'import JoinAxis'
 echo 'open Axis Real Set'
 echo 'set_option maxHeartbeats 2500000'
 echo 'set_option maxRecDepth 8192'
 casecheck(){
   local statement=$1
   if [[ $which = Bad ]]; then statement=$2; fi
   echo "example : $statement := $3"
 }
 casecheck 'chain 0 rows = true' 'chain 0 (rows.set 0 {rows[0] with left := 1}) = true' 'by decide'
 casecheck 'chain 0 rows = true' 'chain 0 (rows.set 29 {rows[29] with left := 1814}) = true' 'by decide'
 casecheck 'chain 0 rows = true' 'chain 0 (rows.set 44 {rows[44] with right := 2399}) = true' 'by decide'
 for spec in 'gain := 106674309' 'plus := 55897141' 'minus := 8028074'; do
  casecheck 'test 42749097 rows[19] = true' "test 42749097 {rows[19] with $spec} = true" 'by decide'
 done
 casecheck 'KerrAxis.alpha (1580/6341)=400/6141' 'KerrAxis.alpha (1580/6341)=400/6140' 'Axis.alpha_seam'
 casecheck 'Ioc (0:ℝ) (12/37) ∪ Ico (1580/6341) 1 = Ioo 0 1' 'Ioc (0:ℝ) (12/37) ∪ Ico (1580/6341) 1 = Ioc 0 1' 'Axis.axis_union'
 casecheck 'pole Real.pi' 'pole (Real.pi/2)' 'Or.inr rfl'
 casecheck '0 < scale 1' '0 < scale 0' 'scale_pos (by norm_num)'
 casecheck '(1580:ℝ)/6341 < 1/4' '(1586:ℝ)/6341 < 1/4' 'by norm_num'
 casecheck '(0.013296:ℝ) ≤ 13296/1000000' '(0.013297:ℝ) ≤ 13296/1000000' 'by norm_num'
 } >"$which.lean"
 cp "$which.lean" ../results/
done
lean -j4 Good.lean > ../results/good.log
if lean -j4 Bad.lean > ../results/bad.log 2>&1; then exit 4; else test "$?" = 1; fi
if grep -Ei 'unknown|unexpected|parser|timeout|panic|recursion|out of memory|sorry' ../results/bad.log; then exit 5; fi
for n in {5..16}; do grep "^Bad.lean:$n:[0-9]*: error:" ../results/bad.log; done
echo 'PASS 12 independent mutations'
