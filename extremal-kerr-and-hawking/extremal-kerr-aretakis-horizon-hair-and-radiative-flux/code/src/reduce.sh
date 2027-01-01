#!/usr/bin/env bash
set -euo pipefail
py=${PYTHON:-python3}
files=(base2.txt fine2.txt base3.txt fine3.txt extension-base.txt extension-fine.txt)
"$py" -B --version
for prog in exact transport independent; do "$py" -B "$prog.py"; done
"$py" -B balls.py "${files[@]}"
"$py" -B balls_independent.py "${files[@]}"
"$py" -B analyze.py "${files[@]}"
"$py" -B compare.py extension-base.txt extension-fine.txt
