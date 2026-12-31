"""Intersect the printed enclosures, including decimal rounding errors, over Q."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as Q
from pathlib import Path
import collections
data=collections.defaultdict(list)
hosts=['arm','alpha','beta']
for host in hosts:
    lines=Path(host+'.log').read_text().splitlines()
    print(lines[0])
    for prec in [256,384,512]:
        assert f'precision {prec} PASS 3110' in lines
        seen=set()
        for line in lines:
            if not line.startswith(f'ball {prec} '):continue
            _,_,pt,k,ball=line.split(' ',4)
            assert (pt,k) not in seen
            seen.add((pt,k))
            s=ball.strip('[]').split(' +/- ')
            mid=Q(s[0]);rad=Q(s[1]) if len(s)==2 else Q(0)
            assert mid!=0 and rad>=0
            data[pt,k].append((mid-rad,mid+rad,rad/abs(mid)))
        print(prec,len(seen))
        assert len(seen)==199
worst=Q(0)
for tag,row in sorted(data.items()):
    assert len(row)==9
    lo=max(x for x,y,z in row);hi=min(y for x,y,z in row)
    worst=max(worst,max(z for x,y,z in row))
    assert lo<=hi,(tag,lo,hi)
    if tag[0]=='rational' and tag[1] in ('k_E','k_B','k_scalar','ratio'):
        x={'k_E':-Q(43808,9765625),'k_B':-Q(43808,9765625),'k_scalar':-Q(8,9765625),'ratio':5476}[tag[1]]
        assert lo<=x<=hi
        print(tag[1],x,'in intersection')
assert worst<Q(1,10**50)
print('maximum relative printed radius < 10^-50')
print('PASS',len(data),'nine-way nonempty intersections')
