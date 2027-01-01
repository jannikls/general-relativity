#!/usr/bin/env bash
set -eu
bash run.sh Cert
bash run.sh Sample
if grep -En '(^|[^a-zA-Z])(sorry|admit|axiom|unsafe|native_decide|sorryAx)([^a-zA-Z]|$)' Cert.lean Sample.lean; then exit 1; fi
if grep -Ei 'warning|error|sorryAx' Cert.log Sample.log; then exit 1; fi
awk '
  FNR==NR && $1=="theorem" { names["\047Soliton."$2"\047"]++; n++; next }
  FNR!=NR {
    if(!($1 in names)||--names[$1]!=0) exit 1
    s=$0; sub(/^.*depends on axioms: /,"",s)
    if(s!=$0) {
      gsub(/propext|Classical.choice|Quot.sound|,| |\[|\]/,"",s)
      if(s!="") exit 1
    } else if(!/does not depend on any axioms/) exit 1
    m++
  }
  END{print "main theorems",n,"axiom reports",m; if(n!=m||n!=137) exit 1}
' Cert.lean Cert.log
test "$(wc -l < Sample.log)" -eq 1
grep -Fx "'Census.exactCensus' does not depend on any axioms" Sample.log
awk -f mutate.awk changes.txt Cert.lean > Mutants.lean
status=0
bash run.sh Mutants || status=$?
echo "Cert and Sample exits 0, Mutants exit $status"
test "$status" = 1
awk '
 NR==FNR {name[++n]=$1; for(i=$2;i<=$3;i++) target[i]=$1; next}
 /^Mutants.lean:[0-9]+:[0-9]+: error/ {
   split($0,a,":"); k=target[a[2]]
   if(k=="" || $0~/unknown|unexpected|invalid|timeout|heartbeat|recursion depth|synthesi|type mismatch|ambiguous|parser|expected/) {print "invalid error",$0; fail=1}
   if(!(k in seen)) print k,$0
   seen[k]++
 }
 END{for(i=1;i<=n;i++) if(seen[name[i]]!=1){print "MISSED",name[i];fail=1}
   print n,"mutations checked"; if(fail || n!=51) exit 1}
' mut.idx Mutants.log
echo PASS
diff -u <(awk '$1=="theorem"{ print "\047Soliton."$2"\047 depends on axioms: [propext, Classical.choice, Quot.sound]"}' Cert.lean) Cert.log
test "$(grep -c ': error' Mutants.log)" -eq 51
test "$(grep -c ': error.*unsolved goals' Mutants.log)" -eq 36
test "$(grep -c ': error.*linarith' Mutants.log)" -eq 12
test "$(grep -c ': error.*ring' Mutants.log)" -eq 3
echo 'PASS exact counts'
