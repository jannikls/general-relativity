#!/bin/bash
set -euo pipefail
mkdir -p evidence
cd lean
M=${M:?set M to the directory containing the built mathlib dependency}
L=${L:-lean}
P=
for d in "$M"/.lake/packages/*/.lake/build/lib/lean; do P=$P:$d; done
export LEAN_PATH=${P#:}
"$L" --version | grep 'version 4.37.1,'
if grep -En 'sorry|admit|^axiom |native_decide' Penrose.lean; then exit 1; fi
cat Penrose.lean > Positive.lean
awk '/^theorem /{print "#print axioms Ray."$2}' Penrose.lean >> Positive.lean
"$L" -j2 Positive.lean > ../evidence/lean.log 2>&1 || { head -140 ../evidence/lean.log; exit 1; }
n=$(grep -c '^theorem ' Penrose.lean)
test "$n" -eq 122
test "$(grep -c 'Ray\.' ../evidence/lean.log)" -eq "$n"
if grep -E 'warning:|sorryAx|error:' ../evidence/lean.log; then exit 1; fi
echo "$n accepted theorems with axiom reports"
# Keep the accepted proofs. Mutate one literal fragment per selected statement.
awk -F'|' '
NR==FNR {from[$1]=$2;to[$1]=$3;next}
/^theorem / {split($0,words," ");name=words[2]; on=(name in from)}
on && NF==0 {on=0}
on {
   k=index($0,from[name])
   if (k) {seen[name]++; $0=substr($0,1,k-1) to[name] substr($0,k+length(from[name]))}
   print
}
END {for(name in from) if(seen[name]!=1) {print "edit mismatch "name > "/dev/stderr";exit 2}}' changes.tsv Penrose.lean > edited
{ echo "import Mathlib.Tactic.Linarith"; cat edited; } > Negative.lean
{ echo "import Mathlib.Tactic.Linarith"; awk -F'|' '{print "theorem witness_"$1" : "$4" := by decide"}' changes.tsv; } > Witness.lean
"$L" -j2 Witness.lean
if "$L" -j2 Negative.lean > ../evidence/mutations.log 2>&1; then exit 1; fi
cp Negative.lean ../evidence/mutations.lean.txt
awk 'NR==FNR {if ($1=="theorem") current=$2; at[FNR]=current;next}
/^Negative.lean:.*: error/ {
 split($1,a,":"); if($0 !~ /omega/) { print; exit 1 }; hit[at[a[2]]]++
}
END {for(i in hit) if (hit[i]!=1) exit 1; if(length(hit)!=n) exit 1}' n="$(wc -l < changes.tsv)" Negative.lean ../evidence/mutations.log || { head -50 ../evidence/mutations.log; exit 1; }
echo "$(wc -l < changes.tsv) distinct failed omega proofs, all counterexample checks accepted"
