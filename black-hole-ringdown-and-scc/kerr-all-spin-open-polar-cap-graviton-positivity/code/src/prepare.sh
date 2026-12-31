#!/bin/bash
set -euo pipefail
mkdir -p results
CXXFLAGS="-std=c++17 -O3 -DNDEBUG -pthread"
case $(uname) in
Darwin) CXXFLAGS="$CXXFLAGS -I/opt/homebrew/include -L/opt/homebrew/lib"; export CLANG_MODULE_CACHE_PATH=$TMPDIR/clang ;;
esac
for t in rates gaps tailb; do c++ $CXXFLAGS src/$t.cpp -lflint -o "$t"; done
hostname; date -u; python3 -c 'import flint; print(flint.__version__,flint.__FLINT_VERSION__)'
