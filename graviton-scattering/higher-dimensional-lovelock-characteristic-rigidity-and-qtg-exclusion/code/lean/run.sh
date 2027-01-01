#!/usr/bin/env bash
set -euo pipefail
source env.sh
for module in CoreProof AuditProof Bridge Rays; do
    if grep -En '\b(sorry|admit|axiom|unsafe|native_decide|implemented_by)\b' "$module.lean"; then exit 2; fi
    lean -j2 -o "$module.olean" "$module.lean"
    echo "PASS $module $(grep -c '^theorem ' "$module.lean")"
done
echo 'import AuditProof' > Inventory.lean
echo 'import Bridge' >> Inventory.lean
echo 'import Rays' >> Inventory.lean
awk '/^theorem /{print "#print axioms Audit."$2}' CoreProof.lean AuditProof.lean Bridge.lean Rays.lean >> Inventory.lean
lean -j2 Inventory.lean > axioms.log
awk '
NR==FNR {
    if ($1=="#print" && $2=="axioms") {
        names[++expected]=$3
        if(seen[$3]++) bad=1
    }
    next
}
{
    quote=sprintf("%c",39)
    prefix=quote names[++n] quote " "
    if(index($0,prefix)!=1) bad=1
    report=substr($0,length(prefix)+1)
    if(report!="does not depend on any axioms" &&
       report !~ /^depends on axioms: \[(propext|Classical\.choice|Quot\.sound)(, (propext|Classical\.choice|Quot\.sound))*\]$/)
        bad=1
}
END {print "AXIOM REPORTS",n; if(bad || n!=148 || n!=expected)exit 1}
' Inventory.lean axioms.log
# Each altered declaration references only CoreProof. The counterfactual
# data count is two higher. The file contains no shared mutated lemmas.
awk '/^theorem ray_/{on=1} /^def gram4/{on=0;exit}
     /^theorem ray_/{old=$(NF-2); $(NF-2)=old+2; print NR+2,$2,old,old+2 > "changes.tsv"}
     {print}
     END{print "end Audit"}' Rays.lean > Mutants.lean
if lean -j2 Mutants.lean > rejections.log 2>&1; then echo "mutation unexpectedly accepted"; exit 3; fi
awk 'NR==FNR {name[$1]=$2;n++;next}
 /error/ {split($1,f,":");i=f[2];if(!(i in name)||seen[i]++||$0 !~ /decide.*proved that the proposition/){print "Unexpected",$0;bad++}else m++}
 /^is false$/{falseCount++}
 END{print "REJECTED",m,"OF",n; if(n!=45 || m!=n || falseCount!=n || bad)exit 4}' changes.tsv rejections.log
echo "PASS"
