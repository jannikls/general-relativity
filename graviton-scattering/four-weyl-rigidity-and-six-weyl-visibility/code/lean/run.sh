#!/bin/bash
set -eu
cd "$(dirname "$0")"
M=${M:?Set M to a project containing a built Mathlib dependency}
L=${L:-lean}
P=
for d in "$M"/.lake/packages/*/.lake/build/lib/lean; do P=$P:$d; done
export LEAN_PATH=${P#:}
"$L" --version | grep 'version 4.37.1,'
mkdir -p ../evidence
test -z "$(grep -E 'sorry|admit|^axiom |native_decide' Audit.lean || true)"
cat Audit.lean > Positive.lean
awk '/^theorem /{print "#print axioms WeylAudit."$2}' Audit.lean >> Positive.lean
"$L" -j2 Positive.lean > ../evidence/lean.log 2>&1 || { cat ../evidence/lean.log; exit 1; }
n=$(grep -c '^theorem ' Audit.lean)
test "$n" -eq 61
test "$(grep -c 'WeylAudit\.' ../evidence/lean.log)" -eq "$n"
if grep -E 'sorryAx|error:' ../evidence/lean.log; then exit 1; fi
# Reject any unlisted dependency, including a new axiom imported indirectly.
awk '
  / does not depend on any axioms$/ {next}
  / depends on axioms: \[.*\]$/ {
    sub(/^.* depends on axioms: \[/,""); sub(/\]$/,"")
    k=split($0,a,", ")
    for(i=1;i<=k;i++) if(a[i]!~/^(propext|Classical\.choice|Quot\.sound)$/) exit 1
    next
  }
  {exit 1}
' ../evidence/lean.log
echo "$n kernel declarations"
for target in Control Mutation; do
  { echo 'import Audit'; echo 'open WeylAudit'; echo 'set_option maxRecDepth 8000'
    awk -F'|' -v t="$target" '{print "theorem test_"$1" : "(t=="Control" ? $2 : $3)" := by decide"}' cases.tsv; } > "$target.lean"
done
"$L" -j2 -o Audit.olean Audit.lean
export LEAN_PATH=.:$LEAN_PATH
"$L" -j2 Control.lean
if "$L" -j2 Mutation.lean > ../evidence/mutations.log 2>&1; then exit 1; fi
awk -F: '/^Mutation.lean:[0-9]+:[0-9]+: error/ { if ($0 !~ /decide/) exit 1; hits[$2]++ }
END { for (i=4;i<=3+n;i++) if (hits[i]!=1) exit 1; if (length(hits)!=n) exit 1 }' n="$(wc -l < cases.tsv)" ../evidence/mutations.log
echo "$(wc -l < cases.tsv) passing controls and corresponding false statements rejected by decide"
