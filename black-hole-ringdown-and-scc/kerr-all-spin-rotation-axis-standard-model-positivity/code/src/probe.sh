#!/bin/bash
source src/env.sh
c++ -O3 -std=c++17 -pthread $flags "src/probe.cpp" -lflint -lmpfr -lgmp -o probe
./probe 256 2 >probe.txt
