#!/usr/bin/env bash
# From the disposable remote copy. No package fetching or bibliography generation.
set -euo pipefail
cd lean
mkdir -p ../logs
L=${LEAN:-lean}
"$L" --version | grep 'version 4.37.1,'
files=(Core16 Ledger Matrices Classification Characters Rigidity Geometry Inputs)
if grep -nEw 'sorry|admit|axiom|unsafe|native_decide|sorryAx|implemented_by' *.lean; then exit 1; fi
printf 'import Inputs\nimport Characters\n' > AuditNames.lean
for f in "${files[@]}"; do
  "$L" -j2 -DwarningAsError=true -o "$f.olean" "$f.lean"
  awk '/^theorem /{print "#print axioms W16."$2}' "$f.lean" >> AuditNames.lean
  echo "$f $(grep -c '^theorem ' "$f.lean") theorems"
done
"$L" -j2 AuditNames.lean > ../logs/axioms.log
count=$(grep -c '^#print axioms ' AuditNames.lean)
test "$count" -eq 500
test "$(grep -c "^'W16\." ../logs/axioms.log)" -eq "$count"
awk -F'[][]' '
/depends on axioms/ {gsub(/propext|Classical.choice|Quot.sound|,| /,"",$2); if(length($2))exit 1; next}
/does not depend on any axioms/ {next}
{print "unexpected axiom report", $0;exit 1}' ../logs/axioms.log
echo "$count theorem declarations checked"
"$L" -j2 -DwarningAsError=true Controls.lean
test "$(grep -c '^example ' Controls.lean)" -eq 64
test "$(grep -c '^example ' Mutations.lean)" -eq 64
echo "64 controls accepted"
status=0
"$L" -j2 Mutations.lean > ../logs/rejections.log 2>&1 || status=$?
test "$status" -eq 1
test "$(grep -c "^is false" ../logs/rejections.log)" -eq "$(wc -l <changes.tsv)"
if grep -Ei 'unexpected token|unknown identifier|type mismatch|heartbeat|recursion depth|timeout|panic|unknown constant|sorry|warning' ../logs/rejections.log; then exit 1; fi
awk -F'[:\t]' '
NR==FNR {if ($1 in name) bad=1; name[$1]=$2; order[++n]=$1;next}
/: error/ {
  if(!($2 in name))bad=1
  hits[$2]++
}
END {
  for(i=1;i<=n;i++){k=order[i];if(hits[k]!=1)bad=1;print k,name[k],hits[k]+0,"rejections"}
  if(bad||n!=64)exit 1
  print n,"of",n,"mutations rejected"
}' changes.tsv ../logs/rejections.log
