#!/bin/sh
# This floating scan regenerates inputs and must be run in a separate copy.
set -eu
python3 -B src/jobs.py > evidence/jobs.txt
c++ -O3 -std=c++17 -pthread src/modes.cpp -o src/modes
src/modes 3 < evidence/jobs.txt > evidence/moments.txt
python3 -B src/analyze.py > evidence/diagnostics.txt
python3 -B src/rates.py > evidence/rates.txt
