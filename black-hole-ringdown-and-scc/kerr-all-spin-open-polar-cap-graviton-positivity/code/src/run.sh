#!/bin/bash
# Called once for each available precision after the independent local tiles,
# the matching shards and the common gain table are available.
set -euo pipefail
p=$1
test "$p" = 256 || test "$p" = 512
hostname; date -u
python3 src/check_layers.py "$p"
python3 src/collect.py "$p"
grep -q '16 independent gain tiles positive' results/cross$p.log
python3 src/exterior.py "$p" >results/exterior$p.log
python3 src/gain.py "$p" check >results/gains$p.log
test "$(grep -c '^G ' results/gains$p.log)" -eq 16
date -u
python3 src/loss.py "$p" >results/loss$p.log
test "$(grep -c '^L ' results/loss$p.log)" -eq 16
date -u
echo "PASS $p"
