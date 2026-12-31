#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
root=$PWD
dir=$(mktemp -d)
trap 'cd "$root"; rm -rf -- "$dir"' EXIT
cp -R checks "$dir/"
mkdir "$dir/orig"
cp -R lean src "$dir/orig/"
cd "$dir"
export TMPDIR="$PWD"
cp -R orig formal
(cd formal; bash src/formal.sh all)
bash checks/lean.sh
test "$(wc -l <all_axioms.txt)" -eq 605
bash checks/powers.sh
echo DEPENDENCIES
cat all_axioms.txt
