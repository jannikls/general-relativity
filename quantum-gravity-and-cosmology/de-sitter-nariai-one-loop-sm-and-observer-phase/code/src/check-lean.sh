#!/usr/bin/env bash
# Run only in fresh scratch with the requested compiler and Mathlib already on the path.
set -euo pipefail
lean --version | grep -E 'version 4\.37\.1(,| )'
if grep -En '(^|[^a-zA-Z])(sorry|admit|axiom|native_decide)([^a-zA-Z]|$)' Certificate.lean; then exit 1; fi
lean -j4 -o Certificate.olean Certificate.lean
echo "BASELINE PASS"
{ echo "import Certificate"; awk '/^theorem / {print "#print axioms Nariai."$2}' Certificate.lean; } > Axioms.lean
lean -j4 Axioms.lean > deps.log
cat deps.log
n=$(grep -c '^theorem ' Certificate.lean)
test "$n" -eq 128
test "$(grep -c 'Nariai\.' deps.log)" -eq "$n"
if grep -vE "does not depend on any axioms|depends on axioms: \[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]" deps.log; then exit 1; fi
echo "AXIOM AUDIT PASS $n"
cat > cases <<'CASES'
positiveCost|0 < x^2/w|0 > x^2/w
energySquare|x^2/w - w|x^2/w + w
energyBlock|= -1|= 1
countByConstraint|= I * bare|= -I * bare
normalizedUp|= 1/|= -1/
normalizedDown|= -1/|= 1/
spherePhase|= -I|= I
exchangePhase|= -I|= I
countSphere|= 1|= -1
relative|= 1|= -1
mixed|= -I|= I
turnsFour|= 9|= 8
jacobi|↔ k = 0|↔ k = 1
brokenProduct|2*D :=|3*D :=
orbitPower|= -1|= -2
multiplicity|then 5|then 4
net|then -2|then -1
photon|then 2|then 1
gap|4 ≤ ev|5 ≤ ev
exchangeOne|= -2|= -1
traceAction|= -a^2/4|= a^2/4
traceVariance|= -3*p*g/2|= -p*g/2
dipoleCancel|= 0|= 1
finiteShift|-3*p/4|+3*p/4
exactAction|1-a*b|1+a*b
homogeneousInverse|/8 :=|/4 :=
junction|r^2-1|r^2+1
horizon|2*r-1|2*r+1
shellDerivative|a=1/6|a=1/3
lengthDerivative|-4*Real.pi/3|-2*Real.pi/3
variance|= 2*Real|= 3*Real
sphereFinite|= -4|= 4
pGravity|653/90|652/90
pPhoton|323/45|324/45
pThree|2623/360|2622/360
pSM|577/72|578/72
enhancement|91/120|90/120
euler|inv 3 4|inv 3 5
logEntropy|= -7|= -6
electric|=1|=2
smearAll|(2/3)|(1/3)
dipoleAll|(1/2)|(1/3)
shellAgrees|-4*Real.pi/3|-3*Real.pi/3
dipoleAllZero|= 0|= 1
CASES
test "$(wc -l < cases)" -eq 44
cat > Prelude.txt <<'LEAN'
import Certificate
namespace Nariai
open Complex Filter
noncomputable section
set_option maxHeartbeats 800000
LEAN
cp Prelude.txt Control.lean
while IFS='|' read -r name old new; do
  awk -v name="$name" '$1=="theorem" && $2==name {s=1;$2="test_" name}
      s && !/^theorem test_/ && !/^ / {exit} s {print}' Certificate.lean > snippet
  cat snippet >> Control.lean
  cp Prelude.txt "$name.lean"
  awk -v old="$old" -v new="$new" '{
    i=index($0,old); if(!done && i){$0=substr($0,1,i-1) new substr($0,i+length(old));done=1}
    print} END{if(!done || old==new)exit 1}' snippet >> "$name.lean" || { echo "mutation failure $name"; exit 1; }
done < cases
lean -j4 Control.lean
echo "UNCHANGED EXTRACTS PASS"
trial() {
  local name="$1" rc=0
  lean -j2 "$name.lean" > "$name.err" 2>&1 || rc=$?
  test "$rc" = 1 && grep -q 'error:' "$name.err" || { echo "unexpected status $name $rc"; return 1; }
  if grep -Ei 'unknown identifier|unexpected token|failed to synthesize|unknown module|timeout|panic|unknown constant|maximum recursion' "$name.err"; then return 1; fi
  echo "REJECT $name exit $rc"
  cat "$name.err"
}
export -f trial
cut -d'|' -f1 cases | xargs -P 3 -n 1 bash -c 'trial "$1" > "$1.result"' trial
while IFS='|' read -r name old new; do
  echo "MUTATION $name  $old -> $new"
  cat "$name.result"
done < cases
echo "MUTATIONS PASS $(wc -l < cases)"
