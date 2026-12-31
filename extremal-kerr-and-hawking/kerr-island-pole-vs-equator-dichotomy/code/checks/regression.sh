#!/bin/bash
# Run in a disposable working directory, with the unmodified distribution in bundle/.
set -euo pipefail
ulimit -c 0
export PYTHONDONTWRITEBYTECODE=1
(cd bundle && python3 src/verify.py)
if (cd bundle && python3 -O src/verify.py) > disabled.log 2>&1; then exit 1; fi
grep 'Run with assertions enabled' disabled.log
cp -R bundle/evidence .
cp -R bundle/checks .
cp bundle/src/*cpp bundle/src/ball.hpp bundle/src/build.sh .
sed 's/y\[j\]=-(2\*l+1)/y[j]=(2*l+1)/' response.cpp > reversed.cpp
for p in response reversed transfer point; do sh build.sh "$p"; done
cp bundle/SHA256SUMS manifest.copy
python3 -u checks/mutate.py
cp manifest.copy bundle/SHA256SUMS
for b in 256 512; do
 cat evidence/rates.txt evidence/sources.txt | ./transfer "$b" 2 > live
 cmp live evidence/darwin.transfer.512
 ./point "$b" 2 < evidence/points.txt > live
 cmp live evidence/darwin.point.512
 ./response "$b" 2 < evidence/sources.txt > live
 cmp live "evidence/linuxB.response.$b"
 echo MATCH point response transfer "$b"
done
(cd bundle && python3 src/verify.py)
