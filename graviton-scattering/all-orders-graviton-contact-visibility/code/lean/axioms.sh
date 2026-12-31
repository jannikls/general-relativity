#!/usr/bin/env bash
set -eu
if grep -En '(^|[^[:alnum:]_])(sorry|admit|axiom|unsafe|native_decide)([^[:alnum:]_]|$)' Audit.lean; then exit 1; fi
cp Audit.lean Inventory.lean
awk '$1=="theorem"{print "#print axioms Audit."$2}' Audit.lean >> Inventory.lean
bash check.sh Inventory.lean >inventory.txt 2>&1
cat inventory.txt
n=$(grep -c '^theorem ' Audit.lean)
test "$n" = "$(grep -c "^'Audit\." inventory.txt)"
if grep -Eq 'sorryAx|warning:|error:' inventory.txt; then exit 1; fi
echo "$n theorem checks complete"
