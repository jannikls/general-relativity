#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD"
uname -sm
clang++ --version
flags=(-std=c++17 -Wall -Wextra -Werror)
libs=(-lflint -lmpfr -lgmp)
if [[ "$(uname -s)" == Darwin ]]; then
    prefix="${BREW_PREFIX:-$(brew --prefix)}"
    for lib in flint mpfr gmp; do
        flags+=("-I$prefix/opt/$lib/include" "-L$prefix/opt/$lib/lib")
    done
    timer=(/usr/bin/time -l)
else
    timer=(/usr/bin/time -f 'rss_kib=%M seconds=%e')
fi
for mode in release sanitize; do
    opts=(-O3 -DNDEBUG)
    if [[ $mode == sanitize ]]; then opts=(-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer); fi
    echo "COMPILE $mode ${flags[*]} ${opts[*]} ${libs[*]}"
    "${timer[@]}" clang++ "${flags[@]}" "${opts[@]}" -DGRID=${GRID:-40} soft.cpp -pthread "${libs[@]}" -o run 2>&1
    for bits in 256 512; do
        echo "BEGIN $mode $bits"
        "${timer[@]}" ./run "$bits" 2>&1
        echo "END $mode $bits"
    done
done
