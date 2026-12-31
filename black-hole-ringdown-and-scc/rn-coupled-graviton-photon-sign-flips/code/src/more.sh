#!/bin/sh
set -eu
ulimit -v 220000
g++ -std=c++17 -O3 edges.cpp -lflint -o edges
g++ -std=c++17 -O3 tail.cpp -lflint -o extra
while read -r q n; do
 ./extra "$q" "$n" 256
 case "$q" in
  0.987*) ./edges "$q" "$n" 7 2 256 0 >raw/edge-$q.log ;;
  0.965*) ./edges "$q" "$n" 9 4 256 1 >raw/edge-$q.log ;;
  0.938*) ./edges "$q" "$n" 13 8 256 0 >raw/edge-$q.log ;;
 esac
done <more.txt
