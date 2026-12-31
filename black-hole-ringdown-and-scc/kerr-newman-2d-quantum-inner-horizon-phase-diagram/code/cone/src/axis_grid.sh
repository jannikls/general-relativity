#!/bin/bash
set -eu
export TMPDIR="$PWD"
g++ -O3 -std=c++17 axis.cpp -o axis
for q in .8 .9 .94 .97 .98 .982 .98238 .983 .985 .98779 .98781 .992 .998 .80094 .80096; do
  echo "$q 6 12 60"
  echo "$q 8 18 76"
done | xargs -P 4 -n 4 ./axis
