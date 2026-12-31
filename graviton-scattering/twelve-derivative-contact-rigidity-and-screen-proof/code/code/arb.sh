#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
case "$(uname -s)" in
  Linux) ulimit -v 950000; cc -O2 code/arb.c -o certify -lflint -lmpfr -lgmp ;;
  Darwin) P=/opt/homebrew; cc -O2 -I$P/include -I$P/opt/flint/include -L$P/lib -L$P/opt/flint/lib code/arb.c -o certify -lflint -lmpfr -lgmp ;;
  *) exit 2;;
esac
uname -sm
./certify evidence/minors.txt
