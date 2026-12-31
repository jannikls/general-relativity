#!/bin/bash
set -euo pipefail
awk -F'|' 'NR==FNR { old[$1]=$2; alt[$1]=$3; next }
FNR==1 { print "import Mathlib\nnamespace Test" }
/^theorem / { split($0,b," "); key=b[2]; use=(key in old) }
!NF {use=0}
use {
 i=index($0,old[key])
 if (i) { $0=substr($0,1,i-1) alt[key] substr($0,i+length(old[key])); n[key]++ }
 print
}
END {for(k in old) if(n[k]!=1) exit 2; print "end Test"}' formal/changes.txt formal/Certificate.lean >formal/Mutants.lean
status=0
bash formal/lean.sh Mutants || status=$?
test "$status" = 1
if grep -Eiq 'unexpected|unknown identifier|timeout|sorry|invalid|unrecognized|maximum|type mismatch|failed to synthesize' logs/Mutants.log; then exit 3; fi
awk 'NR==FNR {if ($1=="theorem") {name[++n]=$2; start[n]=FNR}; next}
/: error:/ {split($1,v,":"); i=n; while(i>0 && start[i]>v[2])i--; if(!i) exit 3; reject[i]=v[2]}
END {if(n!=26)exit 2; for(i=1;i<=n;i++){if(!reject[i])exit 1;print name[i],"rejected at line",reject[i]}}' formal/Mutants.lean logs/Mutants.log > logs/rejections.txt
