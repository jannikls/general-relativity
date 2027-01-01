#!/usr/bin/env bash
# Run in a new directory containing Certificate.lean with compiled Mathlib available.
set -euo pipefail
export LC_ALL=C
: "${M:?Point M to a Lake project with Mathlib as a built dependency}"
L=${LEAN_BIN:-lean}
export LEAN_PATH=$(printf '%s:' "$M"/.lake/packages/*/.lake/build/lib/lean)
"$L" --version | tee version.log
grep -q 'version 4.37.1,' version.log
test ! -e Baseline.lean
test ! -e Mutations.lean
if grep -nE '(^|[^a-zA-Z])(sorry|admit|axiom|unsafe|native_decide|run_tac|implemented_by)([^a-zA-Z]|$)' Certificate.lean; then exit 2; fi
cp Certificate.lean Baseline.lean
awk '/^theorem / { print "#print axioms Cert." $2 }' Certificate.lean >> Baseline.lean
awk '
function emit(s){print s; line++}
function make(    pos,nm,alt,k,first) {
    if (!active) return
    pos=index(block,old)
    if (!pos || pos>index(block,":= by")+4 && index(block,":= by")>0) {print "bad mutation " name > "/dev/stderr";exit 2}
    alt=substr(block,1,pos-1) newtext substr(block,pos+length(old))
    sub(/^theorem /,"theorem mutant_",alt)
    first=line+1
    k=split(alt,tmp,"\n")
    for(j=1;j<k;j++) emit(tmp[j])
    print first,line,name,old " => " newtext > "ranges.txt"
    active=0
}
(/^--! /) {split(substr($0,5),arr," => "); old=arr[1];newtext=arr[2];next}
/^theorem / && old!="" {active=1;block="";name=$2}
active && /^$/ {make();old=""}
active {block=block $0 "\n"; next}
!active {emit($0)}
END {make()}' Certificate.lean > Mutations.lean
# Mutants replace independent statements; subsequent theorems use the baseline.
# Rebuild with originals interleaved to keep all later references unchanged.
mv Mutations.lean scratch.lean
awk '
NR==FNR {
  if ($1=="theorem") {name=$2; keep=1}
  if (keep && $0=="") keep=0
  if (keep) orig[name]=orig[name] $0 "\n"
  next
}
$1=="theorem" && $2~/^mutant_/ {
  name=substr($2,8)
  printf "%s\n",orig[name]
}
{print}' Certificate.lean scratch.lean > Mutations.lean
awk '
NR==FNR {sub(/^[0-9]+ [0-9]+ /,"");a[$1]=$0;next}
/^theorem mutant_/ {id=substr($2,8);first=FNR}
id!="" && /^$/ {print first,FNR-1,a[id];id=""}' ranges.txt Mutations.lean > map.log
"$L" -j2 Baseline.lean > baseline.log 2>&1 || { cat baseline.log; exit 1; }
count=$(grep -c '^theorem ' Certificate.lean)
test "$count" -eq 117
grep -cE "^'Cert.*(depends on axioms|does not depend on any axioms)" baseline.log | grep -qx "$count"
if grep -E "sorryAx|warning:|error:" baseline.log; then exit 3; fi
sed -E "s/^'Cert[^']+' depends on axioms: //;s/^'Cert[^']+' does not depend on any axioms.*//;s/propext|Classical.choice|Quot.sound|[][ ,]//g" baseline.log | awk 'NF {print; bad=1} END{exit bad}'
echo "Baseline exit 0. Declarations checked $count"
rc=0
"$L" -j2 Mutations.lean > mutations.log 2>&1 || rc=$?
test "$rc" = 1
awk '
NR==FNR {lo[++n]=$1;hi[n]=$2;nm[n]=$3;next}
/^Mutations.lean:[0-9]+:[0-9]+: error/ {
  split($0,c,":"); l=c[2]+0;id=0
  for(i=1;i<=n;i++) if(lo[i]<=l && l<=hi[i])id=i
  if(!id || /unknown identifier|unexpected token|maximum|timeout|failed to synthesize|invalid field|unknown constant|type mismatch|expected token|function expected/){print "UNEXPECTED",$0;bad=1}
  else {hits[id]++; if(!reason[id])reason[id]=$0}
}
END{
  for(i=1;i<=n;i++) {
    if(hits[i]) {ok++;print "REJECT",nm[i],reason[i]}
    else {bad=1;print "MISSING",nm[i]}
  }
  print ok,"of",n,"mutants rejected"
  if(n!=40 || bad)exit 1
}' map.log mutations.log > reject.log || { cat reject.log; exit 1; }
test "$(wc -l < map.log)" = "$(grep -c '^--!' Certificate.lean)"
tail -1 reject.log
