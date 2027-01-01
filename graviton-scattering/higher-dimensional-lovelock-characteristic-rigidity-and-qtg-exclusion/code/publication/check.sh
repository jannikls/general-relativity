#!/usr/bin/env bash
# Arguments are the released PDF and an expanded submission source directory.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
test "$#" -eq 2
work=$(mktemp -d)
trap 'rm -f "$work/raw.txt" "$work/numbers.tsv"; rmdir "$work"' EXIT
pdftotext -raw "$1" "$work/raw.txt"
python3 -B "$root/verify.py" "$work/raw.txt" "$2" "$1" > "$work/numbers.tsv"
cmp "$work/numbers.tsv" "$root/verified.tsv"
echo 'PASS complete printed decimal inventory'
