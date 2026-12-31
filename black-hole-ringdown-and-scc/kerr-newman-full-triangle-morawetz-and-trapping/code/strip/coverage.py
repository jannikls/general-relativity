"""Run in the data directory. Arguments are optional location of copied log files."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as F
from collections import Counter
import hashlib,sys
from pathlib import Path
C=Counter()
rows=Path("legacy.txt").read_text().splitlines()
assert len(rows)==5222
leaves={tuple(map(F,line.split())) for line in rows}
assert len(leaves)==5222
def walk(a,b,c,d,dep):
    C['test']+=1
    if (a,b,c,d) in leaves:
        C['ok']+=1
        leaves.remove((a,b,c,d))
        return
    if dep>=11 or not any(a<=l and r<=b and c<=s and t<=d for l,r,s,t in sub):
        assert 2+d*(b+1)-4/b**2<0 or 2+c*(a+1)-4/a**2>F(17,20) or c>(2-a)/a**2,(a,b,c,d)
        C['out']+=1
        return
    if b-a>=d-c:
        h=(a+b)/2
        walk(a,h,c,d,dep+1); walk(h,b,c,d,dep+1)
    else:
        h=(c+d)/2
        walk(a,b,c,h,dep+1); walk(a,b,h,d,dep+1)
groups={}
for l,r,s,t in leaves:groups.setdefault((int(32*l),int(32*s)),[]).append((l,r,s,t))
for i in range(32,64):
    for j in range(32):
        sub=groups.get((i,j),[])
        walk(F(i,32),F(i+1,32),F(j,32),F(j+1,32),0)
assert not leaves
print('canonical pruned exact rational cover',C)
if len(sys.argv)>1:
    p=Path(sys.argv[1])
    for region,n,valid in [('base',680,766),('high',112,1232),('frontier',56,287),('legacy',5222,5222)]:
        digest=set()
        for host in ['arm','limited','linux']:
            for bits in (256,512):
                rows=(p/f'{host}-{bits}-{region}.log').read_text().splitlines()
                assert len(rows)==n+2 and 'failed=0 ' in rows[-1]
                assert f'arb_bits={bits} ' in rows[0]
                leaves=0
                for j,row in enumerate(rows[1:-1]):
                    i,tree=row.split()
                    assert int(i)==j
                    balance=1
                    for a in tree:
                        assert balance>0 and a in 'XY+'
                        balance+=1 if a in 'XY' else -1
                        leaves+=int(a=='+')
                    assert balance==0
                assert leaves==valid
                digest.add(hashlib.sha256(('\n'.join(rows[1:-1])+'\n').encode()).hexdigest())
        assert len(digest)==1
        print(region,n,valid,'matched 6 partition logs, sha256',digest.pop())

