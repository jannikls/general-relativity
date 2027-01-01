#!/usr/bin/env bash
set -euo pipefail
bash run.sh
bash challenge.sh
sed -n "/^awk ' *$/,/^' Inventory.lean axioms.log$/p" run.sh > guard.sh
grep -q 'n!=148' guard.sh
bash guard.sh
cp axioms.log genuine
for test in '1d' 's/Classical.choice/ClassicalXchoice/' 's/Audit.horner_step/Audit.horner_degree/' 's/propext/extraAxiom/'; do
 sed "$test" genuine > axioms.log
 if bash guard.sh; then exit 6; fi
 echo "guard rejected $test"
done
cp genuine axioms.log
awk -F"'" '{if(seen[$2]++)exit 1; counts[$3]++} END{if(NR!=148)exit 2;for(k in counts) print counts[k], k}' axioms.log | LC_ALL=C sort
echo 'PASS 148 distinct names and 57 proof challenges'
