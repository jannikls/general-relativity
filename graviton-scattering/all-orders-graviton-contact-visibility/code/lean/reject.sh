#!/usr/bin/env bash
# Each mutant is the entire proved file with a single literal replacement.
set -eu
i=0
while IFS=$'\t' read -r name old new; do
  i=$((i+1))
  awk -v n="$name" -v a="$old" -v b="$new" '
    $1=="theorem" { active=($2==n) }
    active && !hit && index($0,a) {
      k=index($0,a); $0=substr($0,1,k-1) b substr($0,k+length(a)); hit=1
    }
    {print}
    END{if (!hit) exit 2}' Audit.lean >"Broken$i.lean"
done <"${1:-changes.tsv}"
export N=$i
seq 1 "$N" | xargs -P 3 -n 1 bash -c '
   f="Broken$1.lean"
   status=0
   bash check.sh "$f" >"$f.out" 2>&1 || status=$?
   echo "$status" > "$f.status"
' _
for i in $(seq 1 "$N"); do
  f="Broken$i.lean"
  test "$(cat "$f.status")" = 1
  info=$(sed -n "$i"p "${1:-changes.tsv}")
  name=$(printf "%s" "$info" | cut -f1)
  row=$(grep -m1 "^$f:.*error" "$f.out" | cut -d: -f2)
  test -n "$row"
  actual=$(awk -v r="$row" '$1=="theorem" {n=$2} NR==r {print n;exit}' "$f")
  test "$name" = "$actual"
  if grep -Eq 'unexpected token|unknownIdentifier|unknown constant|timed out|parser error' "$f.out"; then
    echo "bad failure on $name"; exit 1
  fi
  printf "REJECT %s exit=1 %s\n" "$i" "$info"
  grep -m1 -A5 "^$f:.*error" "$f.out"
done
echo "$N targeted rejections"
