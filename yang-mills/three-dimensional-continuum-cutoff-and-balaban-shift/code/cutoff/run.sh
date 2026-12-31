#!/bin/bash
set -euo pipefail
ulimit -c 0
flags=(-std=c++20 -Wall -Wextra -Werror -fno-omit-frame-pointer)
if [[ "$(uname -s)" == Darwin ]]; then
    prefix="${BREW_PREFIX:-$(brew --prefix)}"
    flags+=(-isystem "$prefix/include" "-L$prefix/lib")
    timer=(/usr/bin/time -l)
else
    timer=(/usr/bin/time -f 'rss_kib=%M seconds=%e')
fi
for mode in release sanitize; do
    opts=(-O3 -DNDEBUG)
    if [[ $mode == sanitize ]]; then opts=(-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -ftrapv); fi
    "${timer[@]}" clang++ "${flags[@]}" "${opts[@]}" bridge.cpp -lflint -lmpfr -lgmp -o run 2>&1
    for bits in 256 512; do
        echo "BEGIN $mode $bits"
        "${timer[@]}" ./run "$bits" 2>&1
        for bad in step halve singlet; do
            rc=0; msg=$(./run "$bits" "$bad" 2>&1) || rc=$?
            test "$rc" = 1
            case "$msg" in *"REJECT "*) echo "$msg" | tail -1 ;; *) exit 1 ;; esac
        done
        echo "END $mode $bits"
    done
done
