#!/usr/bin/env bash
# Run in the archive root on Linux. Only a private working copy is changed.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c SHA256SUMS
echo "Archive checksums verified"
root="$PWD"
work=$(mktemp -d "$root/recheck.XXXXXXXX")
trap 'cd "$root"; rm -rf -- "$work"' EXIT
cp -R src data lean receipts logs unshared *.py schedule "$work/"
cd "$work"
mkdir results
for h in alpha beta gamma; do
  for p in 256 512; do
    cp logs/"$h"/{gaps,rates,tail}"$p".txt results/
    python3 src/check_layers.py "$p"
  done
done
for p in 256 512; do
  python3 src/collect.py "$p"
  for f in d x; do cmp "data/$f$p.txt" "$root/data/$f$p.txt"; done
done
python3 src/report.py
for f in verified.txt all.csv rows.md; do cmp "data/$f" "$root/data/$f"; done
python3 src/verify.py
python3 ledger.py
python3 leanlog.py receipts/formal
if [[ $# -eq 2 ]]; then
  (cd "$root"; python3 check_print.py "$1" "$2") >fresh.tsv
  cmp fresh.tsv receipts/print.tsv
elif [[ $# -ne 0 ]]; then
  echo "Supply both the raw PDF text and the compiled bibliography, or neither." >&2
  exit 2
fi
echo "Serialized certificate verified"

