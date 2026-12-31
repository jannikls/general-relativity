#!/bin/bash
set -euo pipefail
# Wait for both sequential precision workers on this host.
until [ "$(wc -l <results/layer256.log)" -ge 16 ] && [ "$(wc -l <results/layer512.log)" -ge 16 ]; do sleep 5; done
for t in dtab gaintm; do c++ -std=c++17 -O3 -pthread -DND=4 src/$t.cpp -lflint -o "${t}4"; done
bash src/boxes.sh "$1"
