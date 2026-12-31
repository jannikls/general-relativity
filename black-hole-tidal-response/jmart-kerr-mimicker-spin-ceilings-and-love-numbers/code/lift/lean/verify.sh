#!/bin/bash
# Run from the package root on the Lean host.
set -eu
mkdir -p log
for mod in Spin Numbers; do
  bash lean/run.sh "lean/$mod.lean" > "log/$mod.log" 2>&1
  n=$(grep -c '^theorem ' "lean/$mod.lean")
  test "$n" = "$(grep -c 'depends on axioms:' "log/$mod.log")"
  test "$n" = "$(grep -c '^#print axioms ' "lean/$mod.lean")"
  if grep -Eq 'sorry|admit|^axiom |native_decide' "lean/$mod.lean"; then exit 1; fi
  if grep -vE '^(Lean \(version 4\.37\.1,|.*depends on axioms: \[(propext|Classical\.choice|Quot\.sound)(, (propext|Classical\.choice|Quot\.sound))*\]$)' "log/$mod.log"; then exit 1; fi
  echo "$mod $n theorems PASS. Axiom inventory checked."
done
ret=0
bash lean/run.sh lean/Mutants.lean > log/Mutants.log 2>&1 || ret=$?
test "$ret" = 1
test "$(grep -c 'error:' log/Mutants.log)" = "$(wc -l < lean/mutations.txt)"
test "$(grep -c '^⊢ False$' log/Mutants.log)" = "$(wc -l < lean/mutations.txt)"
while read -r line name; do
  grep -Eq "^lean/Mutants.lean:$line:[0-9]+: error: unsolved goals" log/Mutants.log
  pos=$(sed -n "${line}p" lean/Numbers.lean)
  neg=$(sed -n "${line}p" lean/Mutants.lean)
  [[ "$pos" == "theorem $name "* && "$neg" == "theorem $name "* ]]
  [[ "$pos" != "$neg" && "${pos#*:= by}" == "${neg#*:= by}" ]]
  echo "$line $name REJECTED"
done < lean/mutations.txt
echo "PASS mutation coverage"
