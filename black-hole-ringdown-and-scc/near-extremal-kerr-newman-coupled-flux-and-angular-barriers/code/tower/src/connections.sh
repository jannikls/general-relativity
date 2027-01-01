#!/bin/bash
set -eu
for bits in 256 512; do
  for tuple in "0 3" "1 3" "0 8" "1 10"; do
    bash validated.sh "$bits" $tuple 160 20 .20
  done
done
