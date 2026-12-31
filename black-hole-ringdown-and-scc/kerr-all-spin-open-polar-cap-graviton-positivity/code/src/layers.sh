#!/bin/bash
set -euo pipefail
run() {
 local p=$1
 date -u
 time ./rates "$p" 1 > results/rates$p.txt
 date -u
 time ./tailb "$p" 1 65 109 > results/tail$p.txt
 date -u
 time ./gaps "$p" < data/grid.txt > results/gaps$p.txt
 date -u
}
run 256 >results/layer256.log 2>&1 &
first=$!
run 512 >results/layer512.log 2>&1
wait "$first"
