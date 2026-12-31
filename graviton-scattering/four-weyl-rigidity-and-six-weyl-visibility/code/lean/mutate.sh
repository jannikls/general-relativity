#!/bin/bash
# Test changed universal statements with their original proofs.
set -euo pipefail
cd "$(dirname "$0")"
M=${M:?Set M to a project containing a built Mathlib dependency}
L=${L:-lean}
P=
for d in "$M"/.lake/packages/*/.lake/build/lib/lean; do P=$P:$d; done
export LEAN_PATH=${P#:}
"$L" --version | grep 'version 4.37.1,'
awk -F'|' '
NR==FNR {from[$1]=$2; to[$1]=$3; n++; next}
FNR==1 {FS=" "; print "import Mathlib.Tactic.Linarith"}
/^theorem / {name=$2; keep=(name in from)}
/^$/ {keep=0}
keep {pos=index($0,from[name]); if(pos){print substr($0,1,pos-1) to[name] substr($0,pos+length(from[name])); hits[name]++} else print}
END {for(k in from) if(hits[k]!=1) exit 1}' changes.tsv Audit.lean > Changed.lean
cp Changed.lean ../evidence/changed.lean.txt
if "$L" -j2 Changed.lean > ../evidence/changed.log 2>&1; then exit 1; fi
awk -F: 'NR==FNR {if ($0~/^theorem /){split($0,a," ");name=a[2];n++} names[FNR]=name; next}
/^Changed.lean:[0-9]+:[0-9]+: error/ {
  if($0 !~ /omega could not prove the goal/) exit 1
  hits[names[$2]]++
}
END {if(n!=19 || length(hits)!=n) exit 1; for(k in hits) if(hits[k]!=1)exit 1}' Changed.lean ../evidence/changed.log
echo '19 changed universal theorem statements rejected by the original omega proofs'
