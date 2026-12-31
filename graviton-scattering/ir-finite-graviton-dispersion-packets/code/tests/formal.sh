set -euo pipefail
cd src
bash moments.sh 2>&1 | tee live.log
bash escape.sh 2>&1 | tee live-extra.log
cmp live.log ../evidence/lean.log
cmp live-extra.log ../evidence/extra.log
echo "both archived logs reproduced byte for byte"
export PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin:$PATH"
base=${MATHLIB_CACHE:?Set MATHLIB_CACHE to the root of a compatible Lake project}
export LEAN_PATH="$PWD:$base/.lake/build/lib/lean:$(echo "$base"/.lake/packages/*/.lake/build/lib/lean | tr ' ' ':')"
while IFS='|' read -r name old new; do
  fn="Against_$name.lean"
  awk -v t="$name" -v old="$old" -v new="$new" '
    /^theorem / {active=$2==t}
    active && !done && index($0,old) {
      k=index($0,old); $0=substr($0,1,k-1) new substr($0,k+length(old)); done=1
    }
    {print}
    END {if(!done)exit 1}' Escape.lean > "$fn"
  first=$(awk -v t="$name" '/^theorem / && $2==t {print NR}' "$fn")
  last=$(awk -v t="$name" '/^theorem / && $2==t {a=1} /^$/ && a {print NR; exit}' "$fn")
  if lean -j 4 "$fn" > out 2>&1;then exit 1;fi
  line=$(awk -F: '/: error:/ {print $2; exit}' out)
  test "$line" -ge "$first" && test "$line" -lt "$last" || { cat out; exit 1; }
  if grep -Ei 'unknown identifier|unexpected token|maximum recursion|timeout|failed to synthesize|out of memory|unknown module|interrupted' out;then exit 1;fi
  echo "EXTRA REJECT $name $old -> $new"
  sha256sum "$fn"
  head -12 out
done <<'MUT'
total|= B :=|= B + 1 :=
moment|= X :=|= X + 1 :=
interpolation|r*hi = t|r*hi = t+1
packet_only_gap|≤ 4/(g*X*c)|≤ 3/(g*X*c)
MUT
echo 'PASS 4 additional rejections'
