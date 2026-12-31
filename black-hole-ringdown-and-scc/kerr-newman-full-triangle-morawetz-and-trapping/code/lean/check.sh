#!/bin/bash
set -euo pipefail
lean --version | grep 'version 4.37.1,'
files="Angular Trapping Bulk Witnesses Reference Gap/Angular Gap/Cubic Gap/Bulk Bridge"
if grep -nE '\b(sorry|admit|axiom|unsafe|native_decide)\b' *.lean Gap/*.lean; then exit 1; fi
: > Combined.lean
: > names
for f in $files; do
 echo "checking $f"
 lean -j4 -o "$f.olean" "$f.lean" > compile.log || { cat compile.log; exit 1; }
 if grep -E ': error|: warning|sorryAx' compile.log; then exit 1; fi
 echo "import ${f//\//.}" >> Combined.lean
 awk '/^namespace /{ns=$2"."} /^theorem /{print "#print axioms " ns $2}' "$f.lean" >> names
done
cat names >> Combined.lean
test "$(sort -u names | wc -l)" = 242
lean -j4 -o Combined.olean Combined.lean > axioms.log || { tail -30 axioms.log; exit 1; }
if grep -E ': error|: warning|sorryAx' axioms.log; then exit 1; fi
test "$(grep -cE 'depends on axioms|does not depend on any axioms' axioms.log)" = 242
sed -n 's/^.*depends on axioms: \[\(.*\)\].*$/\1/p' axioms.log | tr ',' '\n' | sed 's/ //g' | sort -u > used.txt
if grep -Ev '^(propext|Classical.choice|Quot.sound)$' used.txt; then exit 1; fi
cat used.txt
cut -d' ' -f3 names | LC_ALL=C sort > expected
cut -d"'" -f2 axioms.log | LC_ALL=C sort > found
cmp expected found
echo 'verified=242'
cp Mutations.lean.in Mutations.lean
if lean -j4 Mutations.lean > mutants.out 2>&1; then echo "unexpected acceptance"; exit 1; fi
awk -F '\t' 'NR==FNR {lo[$1+0]=$3;hi[$1+0]=$4;name[$1+0]=$2;num++;next}
  /^Mutations.lean:[0-9]+:[0-9]+: error/ {
    split($0,pos,":"); n=pos[2]+0; linked=0
    for(i=1;i<=num;i++) if(n>=lo[i] && n<=hi[i]) {seen[i]=1;linked=1}
    if (!linked) {print "Unmapped diagnostic",$0;err++}
  }
  END {for(i=1;i<=num;i++) {if(seen[i]){print "REJECT",i,name[i];total++}
    else print "MISSING",i,name[i]}
    print "rejected",total,"of",num
    if(total<num || err || num!=33) exit 1}' cases.tsv mutants.out
if grep -Ei 'unknown identifier|unexpected token|maximum number|timeout|unknown constant|sorryAx|failed to synthesize|type mismatch|invalid field|insufficient' mutants.out; then exit 3; fi
echo 'PASS'
cat Gap/{Angular,Cubic,Bulk}.lean > Verified.lean
printf 'import Gap.Angular\nimport Gap.Cubic\nimport Gap.Bulk\n' > Mutants.lean
printf '\nset_option maxHeartbeats 1500000\n' >> Mutants.lean
: > ranges.txt
j=0
while IFS='|' read -r ns th old new; do
  j=$((j+1))
  echo "namespace $ns" >> Mutants.lean
  echo 'noncomputable section' >> Mutants.lean
  echo 'open Real Set' >> Mutants.lean
  a=$(wc -l < Mutants.lean)
  awk -v th="$th" -v old="$old" -v new="$new" -v j="$j" '
    /^theorem / && $2==th {active=1;sub("theorem "th,"theorem mutant_"j)}
    active && !/^theorem mutant_/ && /^[^ ]/ {exit}
    active {
      i=index($0,old)
      if(!changed && i){ $0=substr($0,1,i-1) new substr($0,i+length(old));changed=1 }
      print
    }
    END {if(!changed)exit 2}' Verified.lean >> Mutants.lean
  b=$(wc -l < Mutants.lean)
  echo "$j $ns.$th $((a+1)) $b" >> ranges.txt
  printf 'end\nend %s\n' "$ns" >> Mutants.lean
done < Gap/mutations.txt
if lean -j4 Mutants.lean > mutations.log 2>&1; then echo 'mutations unexpectedly passed'; exit 1; fi
awk 'NR==FNR{n++;name[n]=$2;lo[n]=$3;hi[n]=$4;next}
  /^Mutants.lean:.*error/{
    split($0,a,":"); k=0
    for(i=1;i<=n;i++)if(lo[i]<=a[2]+0 && a[2]+0<=hi[i]){k=i;break}
    if(!k){print "unexpected error", $0;bad=1}
    if(!cnt[k]++)err[k]=$0
  }
  END{for(i=1;i<=n;i++){print i,name[i],cnt[i]?"rejected":"MISSING",err[i];if(!cnt[i])bad=1}
    if(bad||n!=30)exit 1;print "rejected=" n}' ranges.txt mutations.log > rejection.log
cat rejection.log
if grep -Ei 'unknown identifier|unexpected token|maximum number|timeout|unknown constant|sorryAx|failed to synthesize|invalid field|insufficient' mutations.log; then exit 3; fi
grep -Fq "edge C ^ 2 = C ^ 2 + 5" mutations.log
test "$(grep -ic "type mismatch" mutations.log)" = 1
for pair in 'x/M|x/(2*M)' '(L+C)|(L-C)' '(m-t)^2|(m+t)^2' '=2*r|=4*r' '4*l|5*l' 'w-m*(a/D)|w+m*(a/D)'; do
 n=$((${n:-0}+1))
 awk -v key="${pair%|*}" -v repl="${pair#*|}" 'NR==1{print "import Combined";next} NR==2{next}
 {i=index($0,key);if(i){k++;print substr($0,1,i-1) repl substr($0,i+length(key));next}
 sub("Bridge","Attack");print}
 END{if(k!=1)exit 1}' Bridge.lean > "Change$n.lean"
 if lean -j4 "Change$n.lean" > "Change$n.log" 2>&1; then exit 1; fi
 grep -E 'error: (unsolved goals|ring failed|linarith failed|nlinarith failed|omega|Tactic)' "Change$n.log" || { cat "Change$n.log"; exit 1; }
 echo "refused $pair"
done
echo "verified all 69 mutations"
