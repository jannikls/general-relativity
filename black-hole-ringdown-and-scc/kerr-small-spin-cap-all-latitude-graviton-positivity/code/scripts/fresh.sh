#!/bin/bash
source scripts/host.sh
mkdir out
hostname; uname -sm; date -u; echo "workers 2 VSZ $(ulimit -v)"; "${compiler[0]}" --version
"${hash[@]}" src/* src2/* scripts/* >out/inputs
build src/nodes.cpp -o nodes
for b in 256 512;do
 for n in nodes grid ratesK angular;do test ! -e "$n$b";done
 run nodes
 if [ "$b" = 256 ]; then
  for x in grid fark;do build "src/$x.cpp" -o "$x"; done
  build -DJJ=4 src2/angular.cpp -o angular
 fi
 run grid; run fark; run angular
 "${hash[@]}" nodes$b grid$b ratesK$b angular$b >out/$b.products
 cp ratesK$b out/
done
echo COMPLETE
