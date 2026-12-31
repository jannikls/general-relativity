#!/usr/bin/env bash
set -eu -o pipefail
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp -R src data logs "$d/"
cd "$d"
aliascheck(){
 python3 -B - <<'PY'
from pathlib import Path
import sys
sys.path.insert(0,'src')
from assemble import read
p=Path('logs/part1-A.log')
old=p.read_text()
assert old.count('ROW 256 209 ')==1
try:
 p.write_text(old.replace('ROW 256 209 ','ROW 256 -1 '))
 print('accepted',len(list(read('part1-A'))),'rows with aliased index')
finally:p.write_text(old)
PY
}
if aliascheck >"$d"/test 2>&1;then exit 2;fi
grep AssertionError "$d"/test;echo "negative index rejected"
for f in verify assemble transcripts credit_check; do
 if PYTHONOPTIMIZE=1 python3 -B "src/$f.py" >"$d"/test 2>&1;then exit 3;fi
 grep 'requires Python assertions' "$d"/test
done
python3 -B - <<'PY'
import sys
sys.path.insert(0,'src')
import credit_check as c
orig=c.read
c.read=lambda *a: (x for x in orig(*a) if x[0][0]!=120)
try:c.credits(256)
except AssertionError:print('absent m=120 rejected')
else:raise SystemExit(4)
PY
