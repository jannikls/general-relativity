#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export COPYFILE_DISABLE=1 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
if command -v shasum >/dev/null; then shasum -a 256 -c SHA256SUMS > /dev/null
else sha256sum -c SHA256SUMS > /dev/null; fi
test "$(wc -l < SHA256SUMS)" -eq "$(find code scripts evidence lean figures -type f | wc -l | awk '{print $1+3}')"
echo "Input checksums passed"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/screen.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
cp -R lean evidence code scripts README.md Graphs.md "$tmp/"
cd "$tmp"
export TMPDIR="$tmp"
py=${PYTHON:-python3}
case "${1:-check}" in
 check)
    "$py" code/records.py
    cp evidence/minors.txt original
    "$py" code/check.py
    cmp original evidence/minors.txt
    ;;
 exact)
    "$py" code/records.py
    mv evidence expected
    bash code/build.sh
    for f in evidence/*; do cmp "$f" "expected/${f##*/}"; done
    cat evidence/check.log
    for p in independent screen fluxsymbols; do
        "$py" "scripts/$p.py" > received
        cmp received "expected/$p.log"
        tail -1 received
    done
    ;;
 native) bash scripts/arb.sh ;;
 balls) bash code/arb.sh ;;
 lean)
    mv evidence expected
    mkdir evidence
    bash lean/test.sh > evidence/lean_run.log
    for f in evidence/*; do cmp "$f" "expected/${f##*/}"; done
    cat evidence/lean_run.log
    bash scripts/lean.sh > received
    cmp received expected/independent_lean.log
    tail -1 received
    ;;
 negative)
    "$py" code/records.py
    bash code/arb.sh > received
    touch .negative-copy
    "$py" scripts/attacks.py fixed
    ;;
 *) echo "Use check, exact, native, balls, lean or negative" >&2; exit 2 ;;
esac
