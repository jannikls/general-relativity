#!/bin/bash
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cp -R boundary sectors "$tmp/"
reject() {
    local rc=0
    "$@" >"$tmp/transcript" 2>&1 || rc=$?
    test "$rc" = 1
    tail -1 "$tmp/transcript"
}
(
 cd "$tmp/boundary"
 sed 's/Compact.product_cap/Compact.missing_name/' logs/Compact.audit >x
 mv x logs/Compact.audit
 reject sh scripts/check_lean.sh
)
cp boundary/logs/Compact.audit "$tmp/boundary/logs/"
(
 cd "$tmp/boundary"
 sed '1s/: error: .*/: error: unknown identifier invented/' logs/lean/mut/Case1.log >x
 mv x logs/lean/mut/Case1.log
 reject sh scripts/check_lean.sh
 for f in data/*/*.json; do sed 's/"T10"/"fake"/' "$f" >x; mv x "$f"; done
 reject python scripts/compare.py
)
(
 cd "$tmp/sectors"
 echo "'DoubleBubble.ghost' depends on axioms: [NotApproved]" >>logs/audit.log
 reject python scripts/cross.py
)
cp sectors/logs/audit.log "$tmp/sectors/logs/"
(
 cd "$tmp/sectors"
 sed 's/unsolved goals/unknown identifier/' logs/break.log >x
 mv x logs/break.log
 reject python scripts/cross.py
 reject python -O scripts/cross.py
 reject python -OO scripts/cross.py
)
