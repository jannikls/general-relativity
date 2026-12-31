#!/usr/bin/env bash
# Run only in fresh scratch . No lake checkout copied or built.
set -euo pipefail
export PATH="$HOME/.elan/bin:$PATH"
export LEAN_PATH="$(cd "$MATHLIB_PROJECT" && lake env printenv LEAN_PATH)"
tool=+leanprover/lean4:v4.37.1
lean "$tool" --version | tee version.log
grep -q 'version 4.37.1,' version.log
! grep -En '\b(sorry|admit|axiom|unsafe|partial|native_decide)\b' Crown.lean || exit 1
cp Crown.lean Review.lean
awk '/^theorem / {print "#print axioms Crown."$2}' Crown.lean >> Review.lean
lean "$tool" -j4 Review.lean > review.log 2>&1 || { tail -50 review.log; exit 1; }
n=$(grep -c '^theorem ' Crown.lean)
test "$(grep -c "^'Crown\." review.log)" = "$n"
if grep -E "sorry|warning:|error:" review.log; then exit 1; fi
echo "$n clean theorems"
# Isolated clones of statements with their original proofs. Clean declarations are in scope.
awk -F '\t' '
 NR==FNR {name[++nn]=$1; old[$1]=$2; newval[$1]=$3;next}
 {print; line++}
 /^theorem / {split($0,s," "); current=s[2]}
 /^def |^end / {current=""}
 current!="" {body[current]=body[current] $0 "\n"}
 END{
  print "namespace Crown";line++
  for(i=1;i<=nn;i++){
    k=name[i]; t=body[k];p=index(t,old[k]);if (!p || p>index(t,":=")){print "bad edit " k > "/dev/stderr";exit 2}
    t=substr(t,1,p-1) newval[k] substr(t,p+length(old[k]))
    sub("theorem " k,"theorem altered_" k,t)
    count=split(t,arr,"\n")-1;print k,line+1,line+count > "map.txt"
    printf "%s", t;line+=count
  }
  print "end Crown"
 }' changes.tsv Crown.lean > Mutants.lean
if lean "$tool" -j4 Mutants.lean >mutants.log 2>&1; then echo 'mutations accepted'; exit 1; fi
awk 'NR==FNR{nm[++n]=$1;lo[n]=$2;hi[n]=$3;next}
 /^Mutants.lean:[0-9]+:[0-9]+: error/{
   split($0,z,":");hit=0
   for(i=1;i<=n;i++)if(z[2]>=lo[i] && z[2]<=hi[i]){bad[i]++;hit=1}
   if(!hit){print "unexpected error",$0;exit 1}
 }
 END{for(i=1;i<=n;i++){print nm[i],lo[i],hi[i],bad[i]?"rejected":"MISSING";if(!bad[i])fail++}
 print n-fail,"of",n,"mutants rejected";if(fail || n<25)exit 1}' map.txt mutants.log | tee outcomes.log
