#!/bin/bash
set -euo pipefail
export LEAN_PATH=$(printf "%s:" "$M"/.lake/packages/*/.lake/build/lib/lean)
L=${L:-lean}
"$L" --version | grep 'version 4.37.1,'
cp lean/Penrose.lean Full.lean
! grep -E 'sorry|admit|^axiom |native_decide|unsafe|implemented_by' Full.lean || exit 1
awk '/^theorem / {print "#print axioms Ray."$2}' lean/Penrose.lean >> Full.lean
"$L" -j2 Full.lean | tee reports
test "$(wc -l < reports)" -eq 122
grep -Ev "^'Ray\.[A-Za-z0-9_]+' (does not depend on any axioms|depends on axioms: \[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\])$" reports && exit 1
diff <(sed -nE 's/^theorem ([A-Za-z0-9_]+).*/\1/p' Full.lean) <(cut -d"'" -f2 reports | cut -d. -f2)
cp scripts/{Bad,Refute}.lean .
"$L" -j2 Refute.lean
echo "proved $(grep -c '^example ' Refute.lean) negations via explicit specializations"
if "$L" -j2 Bad.lean > errors 2>&1; then exit 1;fi
cat errors
awk 'NR==FNR {if ($1=="theorem") id=$2; who[FNR]=id; next}
 /error:/ {if ($0 !~ /^Bad.lean:.*: error: omega/) exit 1; split($1,p,":"); print who[p[2]]}' Bad.lean errors > failures
diff <(cut -d'|' -f1 scripts/edits.txt) failures
test "$(wc -l < failures)" -eq 38
echo "38/38 statement mutations rejected and disproved"
