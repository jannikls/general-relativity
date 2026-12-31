#!/bin/sh
set -eu
(cd src && sh build.sh band)
mkdir -p results
for bits in 256 384 512; do
 src/band "$bits" 3 < evidence/endpoints.txt > "results/end.$bits"
 cmp "results/end.$bits" evidence/darwin.end.512
done
printf 'W 0.9448 2 5 8\n' | src/band 384 3 > results/weyl.384
grep '^W ' records/supplement.log | cmp - results/weyl.384
