#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1
flags=""
py="${PYTHON:-python3}"
case "$(uname -s)" in
Darwin) flags="-I/opt/homebrew/include -L/opt/homebrew/lib"; n=3;;
Linux) n=4;;
*) exit 2;;
esac
date -u
c++ -DNDEBUG -O3 -std=c++17 -pthread $flags gain.cpp -lflint -lmpfr -lgmp -o gain
for b in 256 512; do
 export BITS=$b
 (cd angular/$b
  "$py" ../../boxes.py
  time ../../gain "$b" "$n" <jobs.txt >gain.txt
  wc -l jobs.txt gain.txt
 )
done
date -u; echo DONE
