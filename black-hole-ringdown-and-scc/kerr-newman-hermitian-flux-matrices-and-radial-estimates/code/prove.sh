#!/bin/bash
set -euo pipefail
base=$PWD
mkdir receipts
cd general/lean
bash replay.sh | tee "$base/receipts/general.log"
cp report/{axioms.log,rejections.txt,inputs.sha256} "$base/receipts/"
source env.sh
for id in general axis; do
 if [[ $id == general ]]; then
   cat >Sample.lean <<'LEAN'
import KerrLimits
import WeightGeometry
open KN
example : K (1/2) 0 (1/8) 2 > 0 := by norm_num [K]
example : physicalDet (1/2) 2 (1/2) 2 1 3 > 0 := by norm_num [physicalDet,detB,detH,del,X,Y,Z,T,linear,moment,coupling]
example : slope 0 0 1 5 2 = 22 := by norm_num [KN.slope,KN.moment]
example : ¬ Bulk 0 0 1 0 0 := by norm_num [Bulk]
example : coupling (1/2) 3 = 2 := by norm_num [coupling]
example : pExp (-2) = 0 := by norm_num [pExp]
LEAN
   sed -e '4,5s/>/</' -e '6s/22/23/' -e '7s/¬ //' -e '8s/= 2/= 4/' -e '9s/= 0/= -1/' Sample.lean >Wrong.lean
   start=4
 else
   cd "$base/axis/lean"
   export LEAN_PATH="$PWD:$LEAN_PATH"
   bash check.sh | tee "$base/receipts/axis.log"
   cp axioms.log "$base/receipts/axis-axioms.log"
   cp mutations.log "$base/receipts/axis-mutations.log"
   cat >Sample.lean <<'LEAN'
import Ends
open KN AxisFactors
example : raw (1/2) 1 0 3 = 1/2 := by norm_num [KN.raw]
example : c 0 (1/4) 3 = -3/2 := by norm_num [AxisFactors.c]
example : n6 0 1 = -64 := by norm_num [KN.n6]
example : (1:ℝ)/100 - (1-(9/10)^2)/27 = 2/675 := by norm_num
LEAN
   sed -e '3s/= 1\/2/= 0/' -e '4s/-3\/2/3\/2/' -e '5s/-64/64/' -e '6s/2\/675/1\/500/' Sample.lean >Wrong.lean
   start=3
 fi
 echo "$id independent Lean controls"
 lean -j2 Sample.lean
 if lean -j2 Wrong.lean >wrong.log 2>&1; then exit 1; fi
 cat wrong.log
 awk -F: -v start="$start" -v end="$(wc -l <Wrong.lean)" '
 /: error/ { if ($1!="Wrong.lean" || $2<start || $2>end || $0!~/unsolved goals/) exit 2; seen[$2]++ }
 END {for(i=start;i<=end;i++) if(!seen[i])exit 3}' wrong.log
 for f in Sample.lean Wrong.lean wrong.log; do cp "$f" "$base/receipts/$id-$f.txt"; done
 echo "$id every changed example failed as expected"
done
