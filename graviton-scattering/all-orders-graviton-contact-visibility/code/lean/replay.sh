#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
bash check.sh
bash axioms.sh >inventory.log
cmp inventory.log ../logs/axioms.log
for label in changes extra; do
    bash reject.sh "$label.tsv" >"$label.log"
    case $label in
        changes) file=mutations;;
        extra) file=extra;;
    esac
    cmp "$label.log" "../logs/$file.log"
    tail -1 "$label.log"
done
