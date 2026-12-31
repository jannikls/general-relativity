#!/bin/bash
source scripts/host.sh
test -s out/512.products
hostname;date -u; echo "workers 2 VSZ $(ulimit -v)"
"${hash[@]}" src2/* src/{outer3,iv}.cpp emit.hpp scripts/rows.sh >out/rowinputs
for x in angular cover;do build -DJJ=4 -DFINITE "src2/$x.cpp" -o "finite_$x"; done
build -DJJ=4 -DFINITE src/outer3.cpp -o outer
build src/iv.cpp -o iv
for b in 256 512;do
 "${hash[@]}" -c out/$b.products
 run finite_angular
 run outer 30 100 30 11
 run iv 1 320
 run finite_cover 2 -1 0 1
 grep -q '^rows done 84$' out/$b.finite_cover
 "${hash[@]}" finite$b >>out/$b.finiteproducts
done
echo COMPLETE
