#!/bin/sh
# Run from the root of a disposable copy. Three workers plus the coordinator.
set -eu
(cd src && sh build.sh band)
mkdir -p results
for bits in 256 512; do
 src/band "$bits" 3 < evidence/bands.txt > "results/band.$bits"
 cmp "results/band.$bits" evidence/darwin.band.512
done
