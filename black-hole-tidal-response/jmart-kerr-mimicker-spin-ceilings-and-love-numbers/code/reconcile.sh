#!/usr/bin/env bash
set -euo pipefail
mkdir -p results
o=$PWD/results
for h in arm alpha beta; do
 cp "records/$h/tides.log" "tides/src/$h.log"
 cp "records/$h/fields.log" "lift/log/$h.log"
 for b in 256 384 512; do
   diff <(tail -n +2 "records/$h/moments-$b.log") <(tail -n +2 "records/beta/moments-$b.log")
   grep -q "^PASS 7396 checks at $b bits" "records/$h/moments-$b.log"
 done
done
cp records/proofs/{Audit,Mutations}.log tides/lean/
(cd tides/lean; python3 -Bu ../src/breaker.py check > "$o/breaker.log")
(cd tides/src; python3 -Bu compare.py > "$o/compare.log")
cp records/proofs/lift-verification.log lift/log/audit.log
cp records/proofs/{Spin,Numbers,Mutants}.log records/symbolic/{ids1,ids2,love,readout,phase,exact,reference}.log lift/log/
python3 -Bu lift/src/report.py > "$o/report.log"
test "$(grep -c 'refused$' records/controls/run.log)" = 66
test "$(sort -u records/proofs/combined.log | wc -l)" = 344
test "$(grep -c 'error:' records/proofs/Challenge.log)" = 6
grep '40 of 40' records/proofs/outcomes.log
grep '42 mutations rejected' "$o/breaker.log"
grep 'PASS mutation coverage' records/proofs/lift-verification.log
grep -q COMPLETE records/alternate/field.log
tail -2 "$o/compare.log"
tail -7 "$o/report.log"
