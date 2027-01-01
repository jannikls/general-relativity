#!/usr/bin/env bash
# In an empty work directory with the source files, reference.json and ref.txt.
set -euo pipefail
umask 077
ulimit -c 0
export PYTHONDONTWRITEBYTECODE=1
python3 -V
c++ --version | head -1
python3 check.py >run.log
cmp reference.json pencils.json
python3 render.py
cmp ref.txt Rays.lean
echo 'PASS byte identity, pencils and Lean statements'
python3 export.py >cases
for file in density flint_check whole; do
 if c++ -std=c++17 -DNDEBUG -fsyntax-only "$file.cpp" 2>compile.err; then exit 1; fi
 grep -q 'requires enabled assertions' compile.err
 echo "REJECT NDEBUG $file"
done
c++ -std=c++17 -O1 -ftrapv density.cpp -o dense
./dense <cases >direct.log
tail -1 direct.log
c++ -std=c++17 -O1 flint_check.cpp -lflint -lgmp -o verify
./verify <cases >flint.log
tail -1 flint.log
python3 transfer.py >transfer.log
c++ -std=c++17 -O1 whole.cpp -lflint -lgmp -o whole
./whole <poly.in >whole.log
tail -1 whole.log
bash negative.sh >negative.log
tail -1 negative.log
for f in span planes flags rebuild space geometric; do
 name=$f
 if test "$f" = planes; then name=jacobi; fi
 python3 "$f.py" >"$name.log"
 tail -1 "$name.log"
done
echo 'PASS complete numerical replay'
