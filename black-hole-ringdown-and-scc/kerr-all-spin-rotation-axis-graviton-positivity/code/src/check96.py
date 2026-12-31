"""Compare archival rates at 96 and 256 bits. This is diagnostic only."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import sys
from pathlib import Path
from fractions import Fraction as F
from assemble import rates,lines
r=rates(Path('src/reference'))
s={}
for j,b in enumerate('ab'):
    for path in Path(sys.argv[1]).glob('r96'+b+'*.txt'):
        for line in lines(path)[1:]:
            i,m,t,x,*_=line.split()
            s[int(i),int(m)+7*j,int(t)]=F(x)
assert r.keys()==s.keys()
print(len(s),'archived 96 vs 256, maximum absolute difference',float(max(abs(s[k]-r[k]) for k in r)))
