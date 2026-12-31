#!/bin/bash
# Keep the accepted theorems and add one changed copy per selected statement.
# Same proof, changed statement. Attribute diagnostics only to that copy's lines.
set -euo pipefail
export PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=2 LEAN_PATH="$PWD"
deps=${LEAN_PACKAGES:?Set LEAN_PACKAGES to the parent directory of mathlib}
for d in "$deps"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$d"; done
lean --version | grep 'version 4.37.1,'
awk -F'|' '
  NR==FNR {from[$1]=$2; to[$1]=$3; wanted++; next}
  /^theorem / {split($0,t," "); name=t[2]}
  /^(def |structure |end Star|\/-)/ {name=""}
  {if(name in from) {
      line=$0
      if(/^theorem /){sub("theorem "name" ","theorem bad_"name" "); line=$0}
      if(!hit[name] && (i=index(line,from[name]))) {
        line=substr(line,1,i-1) to[name] substr(line,i+length(from[name]))
        hit[name]=1; count++
      }
      print line
  }}
  END{if(wanted!=count){for(n in from)if(!hit[n]) print "Missing",n >"/dev/stderr";exit 1}}
' src/mutations.tsv src/Certificate.lean > changes.inc
sed '$d' src/Certificate.lean > Mutants.lean
cat changes.inc >> Mutants.lean
echo 'end Star' >> Mutants.lean
if lean -j2 Mutants.lean >diagnostics.txt 2>&1; then echo 'all mutants accepted';exit 1;fi
awk -v target="$(wc -l <src/mutations.tsv)" '
  NR==FNR {if(/^theorem bad_/) key=substr($2,5); idx[FNR]=key; next}
  /error:/ {split($1,f,":");key=idx[f[2]]
    if(key=="" || $0 !~ /unsolved goals|omega could not prove|linear_combination|linarith failed|ring failed|Tactic .omega. failed/) {
       print "UNEXPECTED",$0; bad=1
    }
    else {seen[key]++; if(seen[key]==1)print "REJECT",key,$0}
  }
  END{for(k in seen)count++; print "rejected statements",count; if(bad||count!=target)exit 1}
' Mutants.lean diagnostics.txt
