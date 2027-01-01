#!/bin/bash
# Run in a fresh remote working directory with LEAN_PATH from the installed Mathlib project.
set -euo pipefail
export LEAN_PATH="${LEAN_PATH}:."
lean --version | tee version.log
grep -Fq 'version 4.37.1,' version.log
files='AxisFactors Flux Geometry Bulk Ends Conservation'
printf 'import Ends\nimport Conservation\n' > Audit.lean
for f in $files; do
  ns=KN
  if [[ $f == AxisFactors ]]; then ns=AxisFactors; fi
  lean -j2 -o "$f.olean" "$f.lean"
  awk -v ns="$ns" '/^theorem /{print "#print axioms " ns "." $2}' "$f.lean" >> Audit.lean
  echo "checked $f $(grep -c '^theorem ' "$f.lean")"
done
lean -j2 Audit.lean > axioms.log
test "$(grep -c '^#print axioms ' Audit.lean)" -eq 147
if grep -Ev "^'(KN|AxisFactors)\.[A-Za-z0-9_]+' (does not depend on any axioms|depends on axioms: \[(Classical\.choice|propext|Quot\.sound)(, (Classical\.choice|propext|Quot\.sound))*\])$" axioms.log; then exit 1; fi
diff -u <(awk '/^#print axioms /{print $3}' Audit.lean) <(cut -d"'" -f2 axioms.log)
test "$(grep -c '^#print axioms ' Audit.lean)" = "$(grep -cE 'depends on axioms|does not depend on any axioms' axioms.log)"
if grep -E 'sorry|admit|^axiom |^unsafe ' AxisFactors.lean Flux.lean Geometry.lean Bulk.lean Ends.lean Conservation.lean axioms.log; then exit 1; fi
echo "audited $(grep -c '^#print axioms' Audit.lean) axiom lists"
# Each copy has a fresh name and no dependents. Dependencies always refer to the unmutated modules.
for mode in Control Mutants; do
  awk -v mode="$mode" '
    BEGIN {print "import Ends\nimport Conservation\nnamespace KN\nopen AxisFactors\nopen scoped ComplexConjugate\nset_option maxHeartbeats 16000000\nset_option maxRecDepth 8192"}
    NR==FNR {split($0,t,"\t");old[t[1]]=t[2];new[t[1]]=t[3];next}
    /^[^ ]/ && !/^theorem / {active=0}
    /^theorem / {name=$2;active=(name in old);if(active){sub("theorem "name" ","theorem test_"name" ");done=0}}
    active {
      p=index($0,old[name]); if(!done && p && (!index($0,":= by") || p<index($0,":= by"))){
        if(mode=="Mutants")$0=substr($0,1,p-1) new[name] substr($0,p+length(old[name]))
        done=1;seen[name]++
      }
      if(index($0,":= by") && !done) {print "missing change "name > "/dev/stderr";exit 2}
      print
    }
    END{for(i in old)if(seen[i]!=1){print "missing theorem "i > "/dev/stderr";exit 3};print "end KN"}' changes.tsv Flux.lean Geometry.lean Bulk.lean Ends.lean Conservation.lean > "$mode.lean"
done
lean -j2 Control.lean > control.log
echo "matched controls compiled"
if lean -j2 Mutants.lean > rejections.log 2>&1; then exit 1; fi
if grep -Ei 'unexpected token|unknown identifier|unknown constant|maximum heartbeats|out of memory|timeout|panic|invalid field|expected token|invalid syntax|stack overflow' rejections.log; then exit 1; fi
awk 'NR==FNR{if(/^theorem test_/){n++;name[n]=$2;start[n]=NR};next}
  /^Mutants.lean:[0-9]+:[0-9]+: error/{
    split($0,v,":");i=n;while(i>0 && start[i]>v[2]+0)i--
    if(!i)exit 5
    if(!found[i]++)diag[i]=$0
  }
  END{for(i=1;i<=n;i++){if(!found[i]){print "NO REJECTION",name[i];fail++}else print name[i],diag[i]}
      print "Proofs rejected:",n-fail,"of",n;if(fail || n!=59)exit 4}' Mutants.lean rejections.log > mutations.log
tail -1 mutations.log
