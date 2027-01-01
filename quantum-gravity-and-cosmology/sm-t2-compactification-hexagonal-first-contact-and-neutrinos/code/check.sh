#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FLINT_NUM_THREADS=1
py=python3
"$py" -B guard.py
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
for program in kernels domain twists run contact recompute plot_data; do
  for flag in -O -OO; do
    if "$py" -B "$flag" "$program.py" 256 >"$tmp/refusal" 2>&1; then exit 1; fi
    grep -q 'requires enabled assertions' "$tmp/refusal"
  done
  if "$py" -B "$program.py" 192 >"$tmp/refusal" 2>&1; then exit 1; fi
done
echo '14 optimized entries and 7 unsupported precisions rejected'
for bits in 256 512; do
  for program in kernels domain twists run contact recompute plot_data; do
    echo "$program $bits"
    "$py" -B "$program.py" "$bits" >"$tmp/$program"
  done
  grep -qx "ALL ASSERTIONS PASSED $bits" "$tmp/run"
  grep -qx "EXTRAS PASSED $bits" "$tmp/contact"
  grep -q '^PASS 64 rows 192 numeric cells' "$tmp/recompute"
  count() { test "$(grep -c "^$2 " "$tmp/$1")" = "$3"; }
  count run ROUND 64
  count run DOMAIN 32
  count run 'TWIST threshold' 3
  count run 'TWIST witness' 5
  count run 'HEX-TWIST sample' 14
  count contact CONTACT 32
  count contact ALL-CHARACTERS 14
  count recompute DOMAIN 32
  count plot_data TOUCH 101
  count plot_data GAP 181
  count plot_data HISTORY 121
  awk '/^ROUND /{gsub(/ /,"\t");print}' "$tmp/run" > "$tmp/main"
  grep '^ROUND' "$tmp/recompute" > "$tmp/second"
  tail -n +2 results.tsv > "$tmp/reference"
  cmp "$tmp/main" "$tmp/reference"
  cmp "$tmp/second" "$tmp/reference"
  awk '$1=="ROUND" && $4=="H"{print}' "$tmp/run" > "$tmp/torus"
  grep '^ROUND ' "$tmp/contact" > "$tmp/crossings"
  cmp "$tmp/torus" "$tmp/crossings"
  grep -E '^(TOUCH|GAP|HISTORY) ' "$tmp/plot_data" > "$tmp/nodes-$bits"
  echo "$bits bits passed for both solvers, 64 rows and 32 torus certificates"
done
cmp "$tmp/nodes-256" "$tmp/nodes-512"
"$py" -B guard.py
