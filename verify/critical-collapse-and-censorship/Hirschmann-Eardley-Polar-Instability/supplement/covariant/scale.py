from pathlib import Path
from decimal import Decimal as D,getcontext
from flint import arb,acb,ctx
from blind_bg import grid
getcontext().prec=100
ctx.prec=260
b=Path('../polar')
def lines(p):return Path(p).read_text().splitlines()
# Common scale from an intersection over every Weyl entry with x<=1.
n=188
x,y,*_=grid(n,9,True)
A=[arb(v) for v in lines('fixed188_9.dat')]
v=[acb(*s.split()) for s in lines('mode2_188_9_0.dat')[1:]]
wt=[]
for i in range(n):
    w=arb(1)
    for j in range(n):
        if i!=j:w*=x[i]-x[j]
    wt.append(1/w)
def interp(f,t):
    if t==1:return f[0]
    g=[w/(t-u) for u,w in zip(x,wt)]
    return sum(k*v for k,v in zip(g,f))/sum(g)
lo=[];hi=[]
for line in lines(b/'weyl.tsv')[1:]:
    z,p,q=line.split()
    if D(z)>1:continue
    r=arb(z)
    t=9*r*r/(1+8*r*r)
    H=interp(v[:n],t)*t
    j=interp(v[n:2*n],t)*t
    B=interp(A[n+1:2*n+1],t)
    J=j*r/B
    for value,num in zip([H+J,H-J],[p,q]):
        amp=3*abs(value)/(4*r*r)
        lo.append((arb(num)/10**10/amp).upper())
        hi.append(((arb(num)+1)/10**10/amp).lower())
print('Weyl entries',len(lo),'scale intersection',max(lo),min(hi))
assert max(lo)<min(hi)
