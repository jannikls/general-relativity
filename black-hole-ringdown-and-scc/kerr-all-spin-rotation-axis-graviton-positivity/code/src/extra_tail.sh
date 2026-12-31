#!/bin/bash
set -eu
for b in 256 512; do
 echo "precision $b maximum kappa 11/1000"
 ./tail "$b" 1 11
done
