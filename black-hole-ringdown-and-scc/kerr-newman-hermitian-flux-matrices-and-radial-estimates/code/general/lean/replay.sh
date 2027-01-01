#!/bin/bash
# Run in a fresh copy with the pinned toolchain. No lake writes.
set -euo pipefail
source env.sh
mods="MatrixFlux Transport Geometry Spectrum Equator Weights WeightGeometry KerrLimits"
mkdir report
date -u
git -C "$PACKAGES/mathlib" rev-parse HEAD
test "$(git -C "$PACKAGES/mathlib" rev-parse HEAD)" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
sha256sum *.lean changes.tsv mutate.awk env.sh replay.sh > report/inputs.sha256
if grep -nE '\b(sorry|axiom|admit|unsafe|native_decide|run_tac)\b' *.lean; then exit 1; fi
for mod in $mods; do
    echo "checking $mod"
    lean -j2 -o "$mod.olean" "$mod.lean"
    echo "import $mod" >> report/Audit.lean
done
awk '/^theorem /{print "#print axioms KN."$2}' *.lean >> report/Audit.lean
lean -j2 report/Audit.lean > report/axioms.log
total=$(grep -c '^#print axioms' report/Audit.lean)
test "$total" -eq 159
test "$(grep -c '^.KN\.' report/axioms.log)" -eq "$total"
if grep -Ev "^'KN\.[A-Za-z0-9_]+' (does not depend on any axioms|depends on axioms: \[(Classical\.choice|propext|Quot\.sound)(, (Classical\.choice|propext|Quot\.sound))*\])$" report/axioms.log; then exit 5; fi
diff -u <(awk '/^#print axioms /{print $3}' report/Audit.lean) <(cut -d"'" -f2 report/axioms.log)
echo "$total theorems kernel checked and axiom lists verified"
for mod in $mods; do
    f=report/Bad$mod
    awk -v plan="$f.plan" -f mutate.awk changes.tsv "$mod.lean" > "$f.lean"
    if lean -j2 "$f.lean" > "$f.log" 2>&1; then echo "mutation pass unexpected"; exit 6; fi
    if grep -Ei 'timeout|heartbeat|unknown identifier|unexpected token|unknown constant|out of memory|stack overflow|invalid field' "$f.log"; then exit 7; fi
    awk -v module="$mod" '
       NR==FNR{for(i=$2;i<=$3;i++) id[i]=$1; need[$1]=1; next}
       /:[0-9]+:[0-9]+: error/{
         split($0,z,":"); who=id[z[2]]
         if(who==""){ print "unattributed",$0 > "/dev/stderr"; exit 8 }
         if(!seen[who]++)print who,module,z[2],"REJECT"
       }
       END{for(w in need)if(!seen[w]){print "missed",w > "/dev/stderr"; exit 9}}' "$f.plan" "$f.log" >> report/rejections.txt
    echo "rejected $mod $(wc -l < "$f.plan")"
done
diff -u <(cut -f1 changes.tsv | sort) <(cut -d' ' -f1 report/rejections.txt | sort)
test "$(wc -l < report/rejections.txt)" -eq 57
echo "PASS $total clean theorems; $(wc -l < report/rejections.txt) live statement mutations rejected"
date -u
