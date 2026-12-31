#!/bin/bash
set -euo pipefail
ulimit -c 0
export TMPDIR="$PWD" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cc=(g++ -O3 -std=c++17 -DNDEBUG -pthread)
lib=(-lflint -lmpfr -lgmp)
bash extended/contours.sh
bash extended/domain.sh
bash extended/sanity.sh
"${cc[@]}" extended/osc.cpp "${lib[@]}" -o osc
./osc 256 0 > first256.log
./osc 512 0 > first512.log
./osc 512 1 > expanded512.log
python3 -O extended/towers.py first256.log first512.log expanded512.log
