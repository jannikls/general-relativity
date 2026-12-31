#!/usr/bin/env bash
# Run with Lean 4.37.1 and Mathlib imports available on LEAN_PATH.
set -euo pipefail
leanbin=${LEAN:-lean}
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cp Packet.lean "$tmp/"
cd "$tmp"
{
"$leanbin" --version | grep 'version 4.37.1'
"$leanbin" -j2 Packet.lean > base.log
grep "depends on axioms" base.log
printf 'theorems '
grep -c '^theorem ' Packet.lean
if grep -Ew 'sorry|admit|axiom' Packet.lean; then exit 1;fi
for op in '13s/= 0/= 1/' '15s/= 3/= 4/' '17s/= 0/= 1/' '19s/+3/+5/' '21s/-2\*w/2*w/' '25s/(b-h)/(b+h)/' '28s/3\*b/4*b/' '29s/=3/=4/' '31s/=2/=3/' '33s/(3+2/(4+2/' '37s/(3+3/(3+4/' '41s/(6+x/(5+x/' '43s/(4\*k\*m/(3*k*m/' '70s|1/60|1/50|'; do
  sed "$op" Packet.lean > Bad.lean
  if cmp -s Packet.lean Bad.lean; then exit 1;fi
  if "$leanbin" -j2 Bad.lean > reject.log 2>&1; then echo "SURVIVED $op";exit 1;fi
  printf 'rejected %s ' "$op"
  grep -m1 '^Bad.lean:.*error:' reject.log
done
echo PASS
} >lean.txt
sed '/^#print axioms/d' Packet.lean > All.lean
awk '/^theorem / { print "#print axioms Packet."$2 }' Packet.lean >> All.lean
"$leanbin" -j2 All.lean > all.txt
grep "^'Packet\." all.txt > axioms.txt
test "$(wc -l < axioms.txt)" -eq 30
if grep -Ev "^'Packet\.[a-z_]+\x27 (depends on axioms: \[(propext|Classical.choice|Quot.sound|, )+\]|does not depend on any axioms)$" axioms.txt | sed "s/'//g" | grep -Ev '^Packet\.[a-z_]+ (depends on axioms: \[(propext|Classical\.choice|Quot\.sound|, )+\]|does not depend on any axioms)$'; then exit 1;fi
for op in 's/J ≤ A+J/J ≤ A-J/' 's/q t < c :=/q t < 0 :=/' 's/8\*m\/j/9*m\/j/'; do
 sed "$op" Packet.lean > Extra.lean
 ! cmp -s Packet.lean Extra.lean || exit 1
 if "$leanbin" -j2 Extra.lean > extra.log 2>&1; then exit 1; fi
 echo "$op" >>extra.txt
 grep -m1 '^Extra.lean:.*error:' extra.log >>extra.txt
done
cat lean.txt axioms.txt extra.txt
