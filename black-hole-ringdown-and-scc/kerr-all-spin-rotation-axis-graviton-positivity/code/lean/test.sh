#!/bin/bash
source config.sh
for m in Spectral ComparisonAxis Rows JoinAxis; do
  lean -j4 -o "$m.olean" "$m.lean" >"$m.log" 2>&1
  echo "checked $m"
  test ! -s "$m.log"
done
if grep -nwE 'sorry|admit|axiom|unsafe|native_decide' Spectral.lean ComparisonAxis.lean Rows.lean JoinAxis.lean; then exit 1; fi
{ echo 'import JoinAxis'
  awk '/^namespace /{ns=$2} /^theorem /{print "#print axioms "ns"."$2}' Spectral.lean ComparisonAxis.lean JoinAxis.lean
} > AllAxioms.lean
lean -j4 AllAxioms.lean >axioms.log
test "$(grep -c 'axioms' axioms.log)" -eq "$(grep -c '^#print axioms' AllAxioms.lean)"
if grep -Ev "depends on axioms: \[(propext|Classical.choice|Quot.sound|, )+\]|does not depend on any axioms" axioms.log; then exit 1; fi
echo "audited $(wc -l <axioms.log) theorems"
# Compile each unchanged theorem in an isolated namespace first, then the
# corresponding one-edit theorem. Require a local error at each declaration.
cat >Baseline.lean <<'HEADER'
import JoinAxis
open Axis KerrAxis Finset Real
set_option maxHeartbeats 2500000
set_option maxRecDepth 8192
HEADER
cp Baseline.lean Mutants.lean
: > locations.txt
i=0
while read -r m line old new; do
 i=$((i+1))
 for f in Baseline Mutants; do
  echo "namespace Case$i" >> "$f.lean"
  awk -v line="$line" -v old="$old" -v new="$new" -v which="$f" '
    /^theorem / {if (NR>line) exit; block=""}
    /^end / {if(NR>line) exit}
    NR==line {at=index($0,old); if(!at) exit 2; if(which=="Mutants") $0=substr($0,1,at-1) new substr($0,at+length(old))}
    {block=block $0 "\n"}
    END {printf "%s",block}' "$m.lean" >> "$f.lean"
  echo "end Case$i" >> "$f.lean"
 done
done <mutations.txt
lean -j4 Baseline.lean > baseline.log 2>&1
if lean -j4 Mutants.lean > rejections.log 2>&1; then exit 2; else test "$?" -eq 1; fi
awk '/^namespace Case/{n++; start=NR+1} /^theorem /{name=$2} /^end Case/{print n,start,NR-1,name}' Mutants.lean >locations.txt
awk -F: '/^Mutants.lean:[0-9]+:[0-9]+: error:/ {print $2}' rejections.log > errors.txt
if grep -Ei 'unexpected token|timeout|unknown identifier|unknown constant|maximum recursion|declaration uses .sorry.|invalid import|out of memory|panic' rejections.log; then exit 3; fi
awk 'NR==FNR{bad[$1]=1;next} {found=0; for(j=$2;j<=$3;j++) if(bad[j]) found=1;
 print $1,$4,(found?"REJECTED":"MISSING"); if(!found) err++} END{if(err || FNR!=42) exit 1}' errors.txt locations.txt
test "$i" -eq 42
echo "PASS $i mutations"
