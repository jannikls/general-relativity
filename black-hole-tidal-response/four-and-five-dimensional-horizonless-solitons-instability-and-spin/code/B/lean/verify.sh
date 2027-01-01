#!/bin/bash
set -eu
perl generate.pl
bash run.sh MB Families Bubble Orbit Lift Refine Bridge Maps Fields GRS >build.log 2>&1
bash run.sh Audit >audit.log 2>&1
n=$(grep -ch '^theorem ' MB.lean Families.lean Bubble.lean Orbit.lean Lift.lean Refine.lean Bridge.lean Maps.lean Fields.lean GRS.lean | awk '{n+=$1}END{print n}')
[ "$n" -eq 150 ]
[ "$(grep -c 'depends on axioms\|does not depend on any axioms' audit.log)" -eq "$n" ]
if grep -E 'sorry|admit|^axiom |native_decide|unsafe ' MB.lean Families.lean Bubble.lean Orbit.lean Lift.lean Refine.lean Bridge.lean Maps.lean Fields.lean GRS.lean audit.log; then exit 1; fi
if grep 'depends on axioms' audit.log | grep -Ev '\[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]$'; then exit 1; fi
bash run.sh Control >control.log 2>&1
rc=0
bash run.sh Mutated >mutated.log 2>&1 || rc=$?
[ "$rc" = 1 ]
if grep -iE 'timeout|heartbeat|unknown identifier|unexpected token|maximum recursion|stack overflow|panic' mutated.log; then exit 1; fi
awk 'NR==FNR {name[NR]=$1; lo[NR]=$2; hi[NR]=$3; n=NR; next}
 /^Mutated.lean:[0-9]+:[0-9]+: error/ {
  split($1,line,":"); k=0
  for(i=1;i<=n;i++)if(line[2]>=lo[i] && line[2]<=hi[i]){k=i;break}
  if(!k)bad=1; else if(!found[k])found[k]=line[2]
 }
 END{for(i=1;i<=n;i++){ print name[i],lo[i],hi[i],found[i]?"REJECTED":"MISSING",found[i]; if(!found[i])bad=1 }
 print "tested",n; if(bad || n!=57)exit 1}' ranges.tsv mutated.log >mutation-summary.log
echo "$n theorem signatures checked"
cat mutation-summary.log
