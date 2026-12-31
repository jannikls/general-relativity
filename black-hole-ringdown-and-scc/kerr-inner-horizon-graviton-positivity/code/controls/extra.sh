#!/bin/bash
# Run from the extracted root on Linux with FLINT 3 and Python dependencies.
set -euo pipefail
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
python3 -B controls/math_checks.py
clang++ -O2 -std=c++17 -ffp-contract=off -pthread -Isrc controls/loop.cpp -lflint -lmpfr -lgmp -o trace
./trace
python3 -B controls/instrument.py
sha256sum controls/* src/fine.cpp data/fine.txt
clang++ -O3 -ffp-contract=off -std=c++17 -pthread -Isrc controls/fresh.cpp -lflint -lmpfr -lgmp -o independent
for p in 256 512;do
 /usr/bin/time -v ./independent "$p" 8 fine >results
 python3 -B - "$p" <<'PY'
from pathlib import Path
import sys
p=sys.argv[1]
def rows(f):
    r={}
    for line in Path(f).read_text().splitlines():
        if line.startswith('ROW '+p+' '):
            k,v=line.split(' : ')
            assert k not in r
            r[k]=v
    return r
s=rows('results')
ref=rows('logs/fine'+('512' if p=='512' else '')+'.log')
assert s.keys()==ref.keys() and len(s)==839
tot=[0]*7
for k in sorted(s):
    if 'ERROR' in s[k]: print(k,s[k]);continue
    a,b=s[k].split(' | ')
    assert b==ref[k],(k,b,ref[k])
    tot=[x+int(y) for x,y in zip(tot,a.split())]
    print('MATCH',k,a)
assert 'FAILED_ROWS 0' in Path('results').read_text()
print('PASS',p,'reverse brackets, backward, tighter, positive slopes, cuts, thermal panels, slabs',*tot)
PY
done
