#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p .build
export TMPDIR="$PWD/.build" CLANG_MODULE_CACHE_PATH="$PWD/.build/clang" XDG_CACHE_HOME="$PWD/.build"
case $(uname -s) in
Darwin) prefix=${FLINT_PREFIX:-$(brew --prefix)}; set -- -isystem "$prefix/include" -L"$prefix/lib" -Iinclude; compiler=clang++ ;;
Linux) set -- -Iinclude; compiler=g++ ;;
*) exit 1 ;;
esac
set -- -std=c++20 -pthread -Wall -Wextra -Werror "$@" nhkn_1loop_cert.cpp -lflint -lmpfr -lgmp
"${CXX:-$compiler}" "$@" -O2 -o .build/release
"${CXX:-$compiler}" "$@" -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -ftrapv -fno-sanitize-recover=all -o .build/sanitize
