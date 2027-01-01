#!/bin/bash
set -eu
for pair in "0 3" "1 3" "0 8" "1 10"; do
  bash infinity.sh "$1" $pair 150 100 .20
done
