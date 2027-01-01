#!/bin/bash
set -eu
[ "$(uname)" != Linux ] || ulimit -v 620000
for k in 0 1; do
  for L in 14 16 18 20 24 28; do
    NT=80 CAP=.31 ./qrtest "$k" "$L" "$L"
    NT=100 CAP=.40 ./qrtest "$k" "$L" "$L"
  done
done
