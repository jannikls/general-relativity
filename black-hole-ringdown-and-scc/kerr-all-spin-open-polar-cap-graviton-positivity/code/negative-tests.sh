#!/bin/bash
set -euo pipefail
ulimit -v 680000
source env.sh
hostname; date -u
for script in src/*.py; do
 for mode in -O -OO; do
  if python3 "$mode" "$script" >reject 2>&1; then echo "unsafe $script"; exit 1;fi
  grep -q 'require Python without' reject
  echo "$mode rejected $script"
 done
done
mkdir -p results
cp logs/beta/{tail*,rates*,check*,gaps*,cross*} results/
python3 src/angsym.py >new.json
cmp new.json data/poly.json
python3 src/ident2.py
for p in 256 512; do
 python3 src/gain.py "$p" plan >new.rows
 cmp new.rows data/gain.rows
 python3 src/trial.py "$p"
 python3 src/sample.py "$p" >new.sample
 test "$(wc -l <new.sample)" -eq 16
 bash src/run.sh "$p" >results/run$p.log
 tail -1 results/run$p.log
 for z in gains loss;do cmp results/$z$p.log logs/beta/$z$p.log;done
done
python3 src/report.py
python3 src/verify.py
for pair in 'data/verified.txt 1s/7569/0/' 'data/final.txt 16d' 'logs/alpha/gains256.log 35s/7569/0/' 'logs/alpha/loss512.log 1s/4846/4847/'; do
 read -r f tweak <<<"$pair"
 cp "$f" save
 sed -i "$tweak" "$f"
 if python3 src/verify.py >reject 2>&1;then exit 2;fi
 grep -q AssertionError reject
 echo "rejected $pair"
 mv save "$f"
done
date -u; echo PATCH-PYTHON-OK
