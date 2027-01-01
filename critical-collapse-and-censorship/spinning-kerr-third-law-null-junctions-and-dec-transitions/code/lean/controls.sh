#!/bin/sh
# Run in the transferred lean directory after check.sh.
set -eu
. ./env.sh
printf 'import Shell\nimport Flux\nimport Patch\n' > Independent.lean
for m in Shell Flux Patch; do
  ns=$m
  if test "$m" = Shell; then ns=Junction; fi
  awk -v ns="$ns" '/^theorem / { print "#print axioms " ns "." $2 }' "$m.lean" >> Independent.lean
done
lean Independent.lean > independent.log
cmp axioms.log independent.log
awk -F"'" '/depends on axioms: \[propext, Classical.choice, Quot.sound\]$/ {if(seen[$2]++)exit 1; n++} END{if(n!=90 || NR!=90) exit 1}' independent.log
if grep -Enw 'axiom|admit|sorry|unsafe' Shell.lean Flux.lean Patch.lean; then exit 1; fi
echo '90 unique independently generated axiom requests agree in order, source scan clean'
{
  head -n 5 Mutants.lean
  while read -r lo hi name rest; do
    from=${rest#| }; good=${from% => *}; bad=${from#* => }
    sed -n "${lo},${hi}p" Mutants.lean | awk -v a="$good" -v b="$bad" '
      { pos=index($0,b);if(pos){$0=substr($0,1,pos-1) a substr($0,pos+length(b)); n++} print }
      END {if(n!=1)exit 3}'
    echo
  done < mutations.txt
} > Restored.lean
lean Restored.lean > restored.log 2>&1 || { cat restored.log; exit 1; }
echo 'restored statements compile together'
while read -r lo hi name rest; do
  head -n 5 Mutants.lean > Single.lean
  sed -n "${lo},${hi}p" Mutants.lean >> Single.lean
  grep -q "^theorem mutant_$name " Single.lean
  if lean Single.lean > single.log 2>&1; then exit 2; fi
  grep '^Single.lean:.*error:' single.log | grep -E 'unsolved goals|linarith failed|Type mismatch|ring failed' > primary
  test "$(grep -c 'error:' single.log)" = 1
  echo "REJECT $name $(cat primary)"
  cat single.log >> isolated.log
done < mutations.txt
echo 'PASS isolated'
