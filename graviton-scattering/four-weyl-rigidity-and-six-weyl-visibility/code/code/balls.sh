#!/bin/bash
set -eu
case "$(uname -s)" in
  Darwin) P=/opt/homebrew; cc -O2 -I$P/include -L$P/lib -I$P/opt/flint/include -L$P/opt/flint/lib code/balls.c -o balls -lflint -lmpfr -lgmp ;;
  Linux) ulimit -v 1100000; cc -O2 code/balls.c -o balls -lflint -lmpfr -lgmp ;;
esac
uname -sm
./balls evidence/minors.txt
