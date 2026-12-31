#!/bin/bash
# Execute a selected check on the machine with the corresponding dependencies.
set -euo pipefail
cd "$(dirname "$0")"
test "$(wc -l < SHA256SUMS)" -eq 52
shasum -a 256 -c SHA256SUMS
mode=${1:-check}
if [[ "$mode" != lean && "$mode" != arb && "$mode" != release ]]; then
    python3 -B src/check_archive.py
fi
root=$PWD
work=$(mktemp -d "${TMPDIR:-/tmp}/stellar.XXXXXXXX")
[[ "$work" == /*/stellar.???????? ]]
trap 'rm -rf -- "$work" && test ! -e "$work" || exit 70' EXIT
trap 'exit 130' INT HUP TERM
echo "Temporary directory $work"
export TMPDIR="$work"
cp -R src "$work/"
cd "$work"
exact_checks() {
  bash src/exact.sh
  for x in coefficients.dat density.dat horizon.dat quotients.tsv cap.txt; do
    cmp "$x" "$root/evidence/$x"
  done
  echo 'All five data products agree.'
}
proof_checks() {
  bash src/lean.sh
  bash src/rows.sh
  bash src/mutate.sh
}
interval_checks() {
  cp "$root"/evidence/*.dat .
  bash src/arb.sh "$1"
  if [[ "$1" == both ]]; then cat release-changes.log; fi
}
case "$mode" in
  check) ;;
  exact) exact_checks ;;
  lean) proof_checks ;;
  arb) interval_checks both ;;
  release) interval_checks release ;;
  all) exact_checks; proof_checks; interval_checks both ;;
  *) echo 'Choose check, exact, lean, arb, release or all' >&2; exit 2 ;;
esac
