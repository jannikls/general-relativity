#!/bin/bash
# Run only in fresh scratch with the sources and lean.sh.
set -euo pipefail
echo "Kernel verification"
bash lean.sh --version
bash lean.sh --version | grep -q 'version 4.37.1,'
files=(Geometry Radiation Consequences Sharp Horizons)
: > Inventory.lean
for f in "${files[@]}"; do
  echo "import $f" >> Inventory.lean
  echo "compiling $f"
  bash lean.sh -o "$f.olean" "$f.lean"
done
for f in "${files[@]}"; do
  awk '/^namespace /{ns=$2} /^theorem /{print "#print axioms " ns "." $2}' "$f.lean" >> Inventory.lean
done
bash lean.sh Inventory.lean > Axioms.log
cat Axioms.log
test "$(grep -c 'depends on axioms\|does not depend on any axioms' Axioms.log)" = "$(grep -c '^#print' Inventory.lean)"
if grep -E 'sorry|admit|^axiom |native_decide' Axioms.log Geometry.lean Radiation.lean Consequences.lean Sharp.lean Horizons.lean; then exit 1; fi
test "$(grep -c '^#print axioms ' Inventory.lean)" = 115
if grep -Ev "^'[A-Za-z0-9_.']+' (does not depend on any axioms|depends on axioms: \[(propext|Classical\.choice|Quot\.sound)(, (propext|Classical\.choice|Quot\.sound))*\])$" Axioms.log; then exit 1; fi
test "$(grep '^#print axioms ' Inventory.lean | LC_ALL=C sort -u | wc -l)" -eq 115
diff -u <(awk '/^#print axioms / {print $3}' Inventory.lean) \
    <(awk '{print substr($1,2,length($1)-2)}' Axioms.log)
echo 'PASS all modules and axiom inventory'
