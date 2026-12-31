#!/bin/bash
# Keep all lines fixed. One batch of changes to independent statements.
set -eu
awk -F'|' 'NR==FNR {a[$1]=$2;b[$1]=$3;next}
  /^theorem / {split($0,t," "); name=t[2]}
  /^#print/ {exit}
  {if(name in a && !done[name] && (p=index($0,a[name]))){
    $0=substr($0,1,p-1) b[name] substr($0,p+length(a[name]));done[name]=1
   };print}
  END {for(n in a) if(!done[n]) {print "missing",n > "/dev/stderr";exit 2}}' changes.tsv Certificate.lean > Mutants.lean
if bash lean-run.sh Mutants.lean > Mutants.log 2>&1; then exit 3; fi
awk 'FILENAME=="changes.tsv" {split($0,a,"|"); want[a[1]]=1; next}
 FILENAME=="Mutants.lean" {if(/^theorem /) name=$2; where[FNR]=name; next}
 /^Mutants.lean:[0-9]+:[0-9]+: error/ {
    split($0,w,":"); name=where[w[2]]; if(!(name in want))bad=1
    if(!seen[name]++) {print name,$0; n++}
 }
 END {for(i in want) if(!seen[i]) {print "missed",i;bad=1}
 print n,"distinct rejected statements"; if(bad || n!=44)exit 1}' changes.tsv Mutants.lean Mutants.log
! grep -Ei 'timeout|heartbeat|unknown identifier|unexpected token|maximum recursion' Mutants.log
