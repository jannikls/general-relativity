#!/usr/bin/env bash
set -euo pipefail
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp -R code lean logs "$scratch/"
(
    cd "$scratch"
    touch .test-copy
    python3 -B code/controls.py | cut -d' ' -f1-5 > controls.txt
    cmp controls.txt logs/A.controls
    cmp controls.txt logs/B.controls
    for f in code/exactdet.c code/neutral.c code/probe.cpp; do
        if cc ${CPPFLAGS:-} -DNDEBUG -E "$f" >/dev/null 2>negative; then exit 1; fi
        grep -q 'Verification requires active assertions' negative
    done
    echo '3 valid controls, 42 negative controls, 3 rejected native builds'
)
