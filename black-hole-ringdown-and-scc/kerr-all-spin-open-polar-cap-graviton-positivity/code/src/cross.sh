#!/bin/bash
set -euo pipefail
p=$1
hostname; date -u; uname -sm; c++ --version | head -1
python3 -c 'import flint; print("python-flint",flint.__version__,"FLINT",flint.__FLINT_VERSION__)'
python3 src/exterior.py "$p"
python3 src/trial.py "$p"
python3 src/sample.py "$p" | ./gaintm4 "$p" 0 1 > results/check$p.txt
test "$(wc -l <results/check$p.txt)" -eq 16
awk '$2<=0{exit 1}' results/check$p.txt
echo '16 independent gain tiles positive'
date -u
