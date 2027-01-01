#!/bin/bash
set -euo pipefail
python -c 'if not __debug__: raise SystemExit("Disable optimized Python before verification")'
ulimit -c 0
h=$1
case "$h" in alpha|beta|gamma)  ;; *) exit 2 ;; esac
if [[ $(uname) == Darwin ]]; then
    opts=(-I/opt/homebrew/opt/gmp/include -L/opt/homebrew/opt/gmp/lib); timing=(-l)
else
    ulimit -v 570000; opts=(); timing=(-v)
fi
mkdir -p logs data/samples
g++ -std=c++17 -O3 "${opts[@]}" code/transport.cpp -lgmpxx -lgmp -o transport
for i in 0 1; do python code/grid.py "$h" "$i" > grid"$i"; done
measure(){
    /usr/bin/time "${timing[@]}" ./transport 9 < grid"$1" > data/samples/"$h"."$1".txt 2> logs/"$h"."$1".time
    test "$(wc -l < data/samples/"$h"."$1".txt)" -eq 112
}
measure 0 & child=$!
measure 1
wait "$child"
echo "$h finished"
