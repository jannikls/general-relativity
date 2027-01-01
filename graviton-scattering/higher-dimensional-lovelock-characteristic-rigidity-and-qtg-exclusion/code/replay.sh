#!/usr/bin/env bash
# Run from the expanded archive. Each computational job needs a new directory.
set -euo pipefail
umask 077
root=$(cd "$(dirname "$0")" && pwd)
if [[ $# -ne 2 ]]; then
    echo 'Usage: bash replay.sh numerical|lean NEW_DIRECTORY' >&2
    exit 2
fi
case $1 in numerical|lean) ;; *) exit 2 ;; esac
mkdir "$2"
work=$(cd "$2" && pwd)
if [[ "$1" == lean ]]; then
    cp "$root"/lean/*.lean "$root"/lean/*.sh "$work/"
    cd "$work"
    bash validate.sh | tee verify.log
    cmp axioms.log "$root/evidence/lean/axioms.log"
    cmp Inventory.lean "$root/evidence/lean/Inventory.lean"
    cmp changes.tsv "$root/evidence/lean/changes.tsv"
    cmp challenge_changes.log "$root/evidence/lean/challenge_changes.log"
    echo 'PASS proof inventory and mutation lists'
else
    cp "$root"/code/* "$work/"
    cp "$root/evidence/pencils.json" "$work/reference.json"
    cp "$root/lean/Rays.lean" "$work/ref.txt"
    cd "$work"
    export TMPDIR="$work"
    for script in profiles.py "$root/publication/verify.py"; do
        for mode in -O -OO; do
            if python3 -B "$mode" "$script" >guard.txt 2>&1; then exit 3; fi
            grep -q '^RuntimeError: Certification requires assertions' guard.txt
        done
    done
    bash numerical.sh | tee verify.log
    python3 -B profiles.py >profiles.log
    for mode in -O -OO; do echo "REJECT $mode profiles" >>profiles.log; done
    for check in direct negative run space span flags geometric jacobi profiles rebuild transfer; do
        cmp "$check.log" "$root/evidence/alpha/$check.log"
    done
    for check in flint whole; do
        sed '$d' "$check.log" >actual
        sed '$d' "$root/evidence/alpha/$check.log" >expected
        cmp actual expected
    done
    echo 'PASS numerical cross-checks'
fi
