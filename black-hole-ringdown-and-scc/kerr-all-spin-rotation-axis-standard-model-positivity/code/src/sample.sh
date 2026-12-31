#!/bin/bash
source src/env.sh
cd result/256
export BITS=256
"$py" ../../src/charges.py 0 1 4 9 15 25 38 50 59 64 66 78 89 92 96 100 104
