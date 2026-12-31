#!/usr/bin/env bash
# Run only in a fresh scratch directory with the four named inputs and lean.sh.
set -euo pipefail
if grep -Ew 'sorry|admit|axiom|native_decide|unsafe|sorryAx|implemented_by' Cert.lean Mutants.lean; then exit 1; fi
cp Cert.lean Checked.lean
awk '/^theorem / {print "#print axioms Rigid."$2}' Cert.lean >> Checked.lean
bash lean.sh Checked.lean > accepted.log 2>&1
head -1 accepted.log
N=$(grep -c '^theorem ' Cert.lean)
test "$N" -eq 111
test "$(grep -c "^'Rigid\." accepted.log)" = "$N"
if grep -E 'sorryAx|: error|: warning' accepted.log; then exit 1; fi
awk -F'[][]' '/depends on axioms/ {gsub(/propext|Classical.choice|Quot.sound|,| /,"",$2); if(length($2))exit 1}' accepted.log
echo "$N theorems accepted and axiom lists checked"
status=0
bash lean.sh Mutants.lean > rejected.log 2>&1 || status=$?
test "$status" = 1
if grep -Ei 'unknown identifier|unexpected token|invalid field|unknown constant|declaration uses|panic|timeout|heartbeats' rejected.log; then exit 1; fi
awk -F'[:\t]' '
 NR==FNR {if ($1 != NR || $2 > $3 || $2 <= last) bad=1; last=$3; name[$1]=$4; for(i=$2;i<=$3;i++) block[i]=$1; n++;next}
 /: error/ {
   if (!($2 in block)){print "unexpected error", $0;bad=1}
   else hits[block[$2]]++
 }
 END {for(i=1;i<=n;i++){print i,name[i],hits[i]+0,"proof errors"; if(!hits[i])bad=1}
 if (bad || n!=38)exit 1;print n,"of",n,"changed statements rejected"}' mutations.tsv rejected.log
