#!/bin/bash
# Run from a fresh source copy. Products stay in the new directory.
set -euo pipefail
case "$1" in alphaBox|betaBox|gammaBox) ;; *) exit 2;; esac
dest=$2
mkdir "$dest"
dest=$(cd "$dest" && pwd)
cp -R src src2 scripts emit.hpp "$dest/"
cp baseline/fresh/src2/* "$dest/src2/"
(cd "$dest"; bash scripts/fresh.sh "$1" >fresh.log)
cp src2/* "$dest/src2/"
if [[ $1 = alphaBox ]];then cp baseline/src2/* "$dest/src2/";cp baseline/scripts/rows.sh "$dest/scripts/";fi
cd "$dest"
bash scripts/rows.sh "$1" >rows.log
source scripts/host.sh
if [[ $1 = alphaBox ]];then build src/k2.cpp -o k2; b=256;run k2 0 20;fi
bash scripts/extra.sh "$1" >extra.log
bash scripts/hostile.sh "$1" >strict.log
bash scripts/jump.sh "$1" >jumps.log
for b in 256 512;do
 "${hash[@]}" -c "out/$b.products"
 "${hash[@]}" -c "out/$b.finiteproducts"
 "${PYTHON:-python3}" scripts/exterior.py "$b" >"out/$b.exterior"
 grep -q '^PASS$' "out/$b.exterior"
done >recheck.log
echo COMPLETE >>recheck.log
echo "Computation finished. Check the numerical records against the ledger."
