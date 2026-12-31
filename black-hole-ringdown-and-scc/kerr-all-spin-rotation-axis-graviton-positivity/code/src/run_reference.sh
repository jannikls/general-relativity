#!/bin/bash
# Historical control only. Keep the original algorithm separate from the certificate.
set -euo pipefail
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
flags=""
py="${PYTHON:-python3}"
if [ "$(uname -s)" = Darwin ]; then flags="-I/opt/homebrew/include -L/opt/homebrew/lib"; fi
# Check the interpreter before staging or compiling.
"$py" -c 'import sys; sys.exit("Verification requires Python assertions.") if not __debug__ else None'
date -u
c++ -DNDEBUG -O3 -std=c++17 -pthread $flags -I. reference/gain.cpp -lflint -lmpfr -lgmp -o original
for b in 256 512; do
 mkdir -p control$b
 (cd control$b
  cp ../reference/*.txt .
  ln -s ../original gain
  for f in loss tailc sweep; do sed -e "s/ctx.prec=256/ctx.prec=$b/g" -e "s/'256'/'$b'/g" ../reference/$f.py > $f.py; done
  "$py" - <<'PY'
from sweep import *
g=[Fr(i,100) for i in range(20)]+[Fr(i,200) for i in range(40,65)]+[Fr(12,37)]
run(list(zip(g,g[1:])),3)
PY
 ) > control$b.txt
 wc -l control$b.txt
done
date -u; echo DONE
