#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C
test -z "$(find . ! -type d ! -type f -print)"
diff -u <(cut -c67- SHA256SUMS) <(find . -type f ! -path ./SHA256SUMS | sort)
sha256sum --strict --quiet -c SHA256SUMS
awk -f rows.awk results/symbolic.txt | cmp - results/growth.tsv
echo "Manifest verified"
test "$#" = 1 || exit 64
case "$1" in
 symbolic) runner=symbolic.sh ;;
 formal) runner=lean/test.sh ;;
 files) exit 0 ;;
 *) exit 64 ;;
esac
d=$(mktemp -d)
trap 'rm -rf -- "$d"; test ! -e "$d"' EXIT
export TMPDIR="$d"
bash "$runner" >"$d/check.txt"
cmp "$d/check.txt" "results/$1.txt"
echo "$1 transcript reproduced"
