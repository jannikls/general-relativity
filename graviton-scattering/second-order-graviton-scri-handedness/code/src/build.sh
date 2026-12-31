#!/bin/bash
set -eu
src=${1:-main}
variant=${2:-release}
flags=(-std=c++17 -Wall -Wextra -Wpedantic)
if [ "$(uname)" = Darwin ]; then
 prefix=$(brew --prefix)
 flags+=("-I$prefix/include" "-L$prefix/lib")
else
 flags+=(-no-pie)
fi
if [ "$variant" = release ];then
 flags+=(-O3 -DNDEBUG)
else
 flags+=(-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
fi
clang++ "${flags[@]}" "$src.cpp" -lflint -lmpfr -lgmp -o "$variant"
