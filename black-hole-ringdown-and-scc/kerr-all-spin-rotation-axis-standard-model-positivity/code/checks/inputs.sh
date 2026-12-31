#!/bin/bash
# Failure tests operate only in an automatically removed working copy.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
root=$PWD
dir=$(mktemp -d)
trap 'cd "$root"; rm -rf -- "$dir"' EXIT
mkdir "$dir/copy"
cp -R . "$dir/copy/"
cd "$dir/copy"
python3 -B src/verify.py
for f in src/*.py;do
 for opt in -O -OO;do
  if python3 -B "$opt" "$f" > ../result 2>&1;then exit 2;fi
  grep -q 'requires assertions' ../result
  echo "rejected $opt $f"
 done
done
if python3 -B src/rational.py > ../result 2>&1;then exit 2;fi
cat ../result
p=data/replay/arm/256/rates.txt
mv "$p" ../hold
if python3 -B src/compare_rates.py > ../result 2>&1;then exit 2;fi
grep 'Wrong replay set' ../result
sed '2s/0.684878/8.684878/' ../hold > "$p"
if python3 -B src/compare_rates.py > ../result 2>&1;then exit 2;fi
grep 'Positive rate mismatch' ../result
mv ../hold "$p"
for file in lean/PoleUnion.lean src/jbox.hpp logs/arm/512/gain.txt data/cover.csv; do
  cp "$file" ../hold
  printf '\n' >> "$file"
  if python3 -B src/verify.py >../result 2>&1;then exit 2;fi
  grep -Fx "AssertionError: $file" ../result
  mv ../hold "$file"
done
python3 -B src/assembly.py --emit
python3 -B src/verify.py
echo INPUTS_OK
