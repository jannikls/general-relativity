#!/usr/bin/env bash
# Run in a fresh directory using only entries on the checked list.
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
base=$(cd "$(dirname "$0")" && pwd)
export base
cd "$base"
d=$(mktemp -d "${TMPDIR:-/tmp}/weyl.XXXXXXXX")
trap 'cd / && rm -rf -- "$d"' EXIT
trap 'exit 130' INT TERM HUP
export TMPDIR="$d"
while read -r hash file; do
  [[ "$hash" =~ ^[0-9a-f]{64}$ && "$file" =~ ^[A-Za-z0-9_][A-Za-z0-9_./-]*$ && "$file" != *..* && -f "$file" && ! -L "$file" ]]
  mkdir -p "$d/$(dirname "$file")"
  cp "$file" "$d/$file"
done < SHA256SUMS
cp SHA256SUMS "$d"
cd "$d"
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS >/dev/null; else shasum -a 256 -c SHA256SUMS >/dev/null; fi
echo 'SHA256SUMS checked'
export PY=${PY:-python3}
case "${1:-}" in
  formal)
    export LEAN_PATH=.:${LEAN_PATH:-}
    (cd planes/code
     bash check_lean.sh > lean.log
     for f in accepted rejected lean; do cmp "$f.log" "$base/planes/logs/formal/$f.log"; done
     tail -1 lean.log)
    bash independent/formal.sh ;;
  algebra) bash independent/algebra.sh ;;
  cross) for seed in seed37 seed73; do "$PY" independent/witnesses.py "$seed"; done
    "$PY" independent/symbolic.py
    "$PY" independent/supplement.py ;;
  challenges) bash independent/challenges.sh ;;
  *) echo 'Usage: bash verify.sh formal|algebra|cross|challenges' >&2; exit 2 ;;
esac
echo "PASS $1"
