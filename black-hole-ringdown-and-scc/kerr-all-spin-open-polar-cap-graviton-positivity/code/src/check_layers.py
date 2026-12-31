"""Structural checks on the host's raw certificates; check the numerical columns separately in gain.py and loss.py."""
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
import sys
from decimal import Decimal as D
p=sys.argv[1]
assert p in ('256','512')
def lines(f):return open(f).read().splitlines()
g=lines('results/gaps'+p+'.txt')
assert len(g)==len(lines('data/grid.txt'))==17871
for src,r in zip(lines('data/grid.txt'),g):
 k,x,y,_,_=src.split();j,a,b,n,N=map(int,r.split())
 assert (j,a,b)==(int(k),D(x)*1000,D(y)*1000) and n==1 and N>j+3 and a<b
tail=lines('results/tail'+p+'.txt')
assert len(tail)==2 and tail[0].split()[:4]==['boxes','113040','undecided','0']
assert tail[1].split()=='undecided by chart A 0 B1 0 B2 0'.split()
raw=lines('results/rates'+p+'.txt')
assert len(raw)==3095
R={}
for line in raw[:-1]:
 i,j,t,r,h,_=line.split()
 assert (int(i)>0 or 65<=int(h)<=150) and D(r)*10**6==round(float(r)*10**6)
 R[int(i),int(j),int(t)]=D(r)
assert set(R)=={(i,j,k) for i in range(34) for j in range(7) for k in range(13)}
low=min(x for (i,j,k),x in R.items() if not j)
assert low>D('.24')
print('precision',p,'inertia',len(g),'one negative pivot each, contour',len(R),'nonpositive rates',sum(x<=0 for x in R.values()),'high M min',low)
print(tail[0])
