#!/bin/bash
set -euo pipefail
ulimit -c 0
if [[ $(uname) == Darwin ]]; then
  shasum -a 256 code/arb.cpp logs/{minor,contact-minors}.txt
  c++ -std=c++17 -O2 -pthread -I/opt/homebrew/include -I/opt/homebrew/opt/gmp/include -I/opt/homebrew/opt/mpfr/include -L/opt/homebrew/lib code/arb.cpp -lflint -o verify
else
  ulimit -v 1800000
  echo "address space limit KiB: $(ulimit -v)"
  sha256sum code/arb.cpp logs/{minor,contact-minors}.txt
  /usr/bin/time -f "compiler peak %M KiB" c++ -std=c++17 -O2 -pthread code/arb.cpp -lflint -lgmp -o verify
fi
cd logs
if [[ $(uname) == Darwin ]]; then ../verify; else /usr/bin/time -f "Arb peak %M KiB" ../verify; fi
