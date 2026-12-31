set -euo pipefail
(cd planes
 "$PY" code/verify.py | cmp - RESULTS.tsv
 for seed in 37 73; do (
   ref="$base/planes"
   mkdir testing$seed
   cp code/* testing$seed/
   cd testing$seed
   "$PY" characters.py > chars.log
   "$PY" minors.py "$seed" > minors.log
   for f in recheck kernel exact weyl balls; do "$PY" "$f.py" > "$f.log"; done
   for f in "$ref/evidence/seed$seed"/*.json; do cmp "$f" "${f##*/}"; done
   for f in *.log; do cmp "$f" "$ref/logs/seed$seed/$f"; done
   "$PY" mutate.py
   cmp Mutants.lean "$ref/code/Mutants.lean"
   cmp mutations.tsv "$ref/code/mutations.tsv"
   echo "Seed $seed graphs, certificates and precision checks matched"
 ); done)
(cd screens
 "$PY" src/verify.py
 "$PY" src/count.py > data/counts.tsv
 for f in build obstruction export recheck expanded; do
    "$PY" "src/$f.py" > "logs/$f.log"
    cmp "logs/$f.log" "$base/screens/logs/$f.log"
    echo "$f matched"
 done
 for f in formal ledger geometry mutate; do "$PY" "src/$f.py"; done
 for f in lean/* data/*; do cmp "$f" "$base/screens/$f"; done
 echo 'All integer matrices, probe tables and proof inputs matched'
 "$PY" src/pack.py > probes.txt
 "${CXX:-c++}" -O2 -std=c++17 -DNDEBUG src/mod.cpp -o mod
 for pair in repeat:67291 seed37:68213 seed73:67752; do
   for prime in 1000000007 1000000009 998244353; do
     ./mod "$prime" "${pair#*:}" < probes.txt
   done > fresh.mod
   tail -n +3 "logs/${pair%:*}.mod" | cmp - fresh.mod
   echo "Three prime runs matched for ${pair#*:}"
 done)
