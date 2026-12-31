#!/bin/bash
set -eu
LEAN=${LEAN:-lean}
version=$("$LEAN" --version)
echo "$version"
[[ "$version" == *"version 4.37.1,"* && $# -gt 0 ]] || exit 1
for f in "$@"; do
 (set +e; "$LEAN" -j2 "$f.lean" > "$f.log" 2>&1; echo "$f status $?" >> "$f.log") &
done
wait
failed=0
for f in "$@"; do
 tail -1 "$f.log"
 grep -E 'error|sorryAx' "$f.log" | head -8 || true
 case "$f" in
  Bad*)
   n=$(grep -c '^theorem mutant_' "$f.lean" || true)
   [[ $(tail -1 "$f.log") == "$f status 1" && "$n" -gt 0 &&
      $(grep -c 'error:' "$f.log") == "$n" &&
      $(grep -Ec 'error: (ring failed|unsolved goals)' "$f.log") == "$n" ]] || failed=1 ;;
  *)
   [[ $(tail -1 "$f.log") == "$f status 0" ]] || failed=1
   if grep -Eq 'sorry|admit|error:' "$f.log"; then failed=1; fi ;;
 esac
done
exit "$failed"
