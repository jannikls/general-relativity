#!/usr/bin/env bash
# Generate a fresh run in an empty output directory.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
pythonbin=${PYTHON:-python3}
worker=${1:-linux}
case $worker in arm|linux|aux) ;; *) exit 2;; esac
out=${2:-results}
mkdir "$out"
cp verify.cpp enclosure.cpp wave.py weak.py controls.py focal.py independent.py tensor_check.py "$out/"
cd "$out"
"${CXX:-g++}" -std=c++17 -O2 verify.cpp -lflint -o verify
./verify > "arb_$worker.txt"
if [[ $worker == aux ]]; then exit 0; fi
if [[ $worker == linux ]]; then
    "${CXX:-g++}" -std=c++17 -O2 enclosure.cpp -lflint -o enclosure
    ./enclosure > enclosure.txt
    "$pythonbin" -B independent.py > independent.txt
fi
"$pythonbin" -B wave.py 2,1e-15,0.5,16,6 2,1e-15,0.5,24,10 2,1e-15,0.5,34,14 3,1e-15,0.5,16,9 3,1e-15,0.5,24,15 3,1e-15,0.5,34,21 2,.0002,0.5,16,6 2,.0002,0.5,24,10 2,.0002,0.5,34,14 3,.0002,0.5,16,9 3,.0002,0.5,24,15 3,.0002,0.5,34,21 2,.002,0.32,16,6 2,.002,0.32,24,10 2,.002,0.32,34,14 3,.002,0.32,16,9 3,.002,0.32,24,15 3,.002,0.32,34,21 2,.006,0.5,16,6 2,.006,0.5,24,10 2,.006,0.5,34,14 3,.006,0.5,16,9 3,.006,0.5,24,15 3,.006,0.5,34,21 2,.022,0.5,16,6 2,.022,0.5,24,10 2,.022,0.5,34,14 3,.022,0.5,16,9 3,.022,0.5,24,15 3,.022,0.5,34,21 > "refined_$worker.csv"
"$pythonbin" -B controls.py spin,16,8 spin,24,14 spin,32,20 dilation,16,8 dilation,24,14 dilation,32,20 mixed,16,8 mixed,24,14 mixed,32,20 fast,16,8 fast,24,14 fast,32,20 binary,16,8 binary,24,14 binary,32,20 close,16,8 close,24,14 close,32,20 tight,16,8 tight,24,14 tight,32,20 trumpet,16,8 trumpet,24,14 trumpet,32,20 triaxial,16,8 triaxial,24,14 triaxial,32,20 > "controls_$worker.csv"
"$pythonbin" -B focal.py binary,18,10 binary,24,18 binary,32,22 close,18,10 close,24,18 close,32,22 tight,18,10 tight,24,18 tight,32,22 orbital,18,10 orbital,24,18 orbital,34,26 > "focal_$worker.csv"
"$pythonbin" -B controls.py highspin,18,10 highspin,28,18 highspin,36,26 hightrumpet,18,10 hightrumpet,28,18 hightrumpet,36,26 > "high_$worker.csv"
if [[ $worker == linux ]];then
    "$pythonbin" -B weak.py 2,1e-15,0.5,128,10 2,1e-15,0.5,256,10 2,1e-15,0.5,512,10 3,1e-15,0.5,128,15 3,1e-15,0.5,256,15 3,1e-15,0.5,512,15 2,.0002,0.5,128,10 2,.0002,0.5,256,10 2,.0002,0.5,512,10 3,.0002,0.5,128,15 3,.0002,0.5,256,15 3,.0002,0.5,512,15 2,.002,0.32,128,10 2,.002,0.32,256,10 2,.002,0.32,512,10 3,.002,0.32,128,15 3,.002,0.32,256,15 3,.002,0.32,512,15 2,.006,0.5,128,10 2,.006,0.5,256,10 2,.006,0.5,512,10 3,.006,0.5,128,15 3,.006,0.5,256,15 3,.006,0.5,512,15 2,.022,0.5,128,10 2,.022,0.5,256,10 2,.022,0.5,512,10 3,.022,0.5,128,15 3,.022,0.5,256,15 3,.022,0.5,512,15 > weak.csv
    "$pythonbin" -B tensor_check.py > tensor.txt
fi
