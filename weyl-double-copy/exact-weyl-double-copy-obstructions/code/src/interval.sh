#!/bin/bash
# Remote payload
set -euo pipefail
cd src
uname -sm
shasum -a 256 balls.cpp coeffs.h
case "$(uname -s)" in
Darwin)
  prefix=$(brew --prefix)
  clang++ -std=c++17 -O2 -pthread -I"$prefix"/opt/{flint,gmp,mpfr}/include -L"$prefix/opt/flint/lib" balls.cpp -lflint -o check
  ./check;;
Linux)
  ulimit -v 1200000
  echo "address space cap KiB $(ulimit -v)"
  /usr/bin/time -f "compiler peak RSS KiB %M" g++ -std=c++17 -O2 -pthread balls.cpp -lflint -o check
  /usr/bin/time -f "run peak RSS KiB %M" ./check;;
*) exit 2;;
esac
