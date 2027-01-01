#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
python3 -B -c 'import sys,sympy;print("Python",sys.version.split()[0],"SymPy",sympy.__version__)'
for script in src/kerr src/junction src/stress src/constraints src/profile tests/geometry tests/stress-general; do
  file=evidence/${script#*/}.txt
  rc=0
  python3 -B "$script.py" > "$file" 2>&1 || rc=$?
  echo "$script exit=$rc"
  test "$rc" = 0
done
