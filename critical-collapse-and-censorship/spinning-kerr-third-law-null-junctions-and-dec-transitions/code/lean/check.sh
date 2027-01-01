#!/bin/sh
set -eu
. ./env.sh
for n in Shell Flux Patch; do
  lean -o "$n.olean" "$n.lean"
  echo "$n compiled"
done
lean Audit.lean > axioms.log
cat axioms.log
test "$(grep -c 'depends on axioms\|does not depend on any axioms' axioms.log)" -eq 90
if grep -E 'sorry|admit|^axiom |^unsafe ' Shell.lean Flux.lean Patch.lean axioms.log ; then exit 1; fi
if grep -v 'depends on axioms: \[propext, Classical.choice, Quot.sound\]' axioms.log; then exit 4; fi
if lean Mutants.lean > negative.log 2>&1; then exit 2; fi
if grep -Eiq 'ambiguous|unknown identifier|unexpected token|maximum number of heartbeats|timeout' negative.log; then exit 5; fi
awk -F: '/^Mutants.lean:[0-9]+:[0-9]+: error/ { print $2 }' negative.log > lines
while read -r lo hi name rest; do
  awk -v a="$lo" -v b="$hi" '$1>=a && $1<=b {ok=1} END{exit !ok}' lines || { echo "MISSED $name"; exit 3; }
  echo "REJECT $name"
done < mutations.txt
echo 'PASS all mutation ranges'
