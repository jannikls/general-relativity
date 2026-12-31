"""Fresh adaptive Arb proof of a floor in D4. Uses S8 geometry envelopes."""
import os
from flint import arb as R,ctx
from collections import Counter
ctx.prec=320
ctx.threads=1
def interval(a,b): return R(a).union(R(b))
f=interval(22,27)/1000
hq=interval(24,29)/1000
goal=R(95439583380)/10**12
counts=Counter()
lowest={}
def record(tag,x):
    if not x>goal: return False
    if tag not in lowest or lowest[tag]>x.lower(): lowest[tag]=x.lower()
    counts[tag]+=1
    return True
def verify(v,y,tail):
    k=v*v
    b=k+f
    t=y*y
    n=t/k
    H=b*hq
    h=2-3*y
    d=R('11.98')-12*y-5*t
    T=4-4*y-3*t
    C=h*(k*(4-9*t)+8*t)+f*(h*(4-17*t-8*f*n)+16*n*(2-y))
    if not (C>0 and d>0 and T>R('.02')): return False
    A=h*(k*(15*t*y-46*t-12*y+24)+16*(2-y)*t)
    A+=f*(48-96*y-120*t+296*t*y-93*t*t+n*(128-128*y-224*t)+256*n*n)
    A-=16*n*(f*f*(3*t-8*y+4+16*n)+8*H*n)
    a=256*H*(b-1)*n
    J=256*H*n*(4*H*n-(b-1)*b*T)
    if tail:
        A1=A-a*R('1.21')
        if not (J<0 and A1>0 and 3*A1+2*J>0): return False
        return record('axis',C*C-A*R('.0063')+J*R('.000256')) and record('integer',C*C)
    if not (A-a/25>0 and record('low',C*C-R('.023')*A+min(J.lower(),R(0))/25)): return False
    # z>=1/5 => X<=-z(3.16 z-.53). Bound the linear + quadratic term together.
    def subdivide(i,N):
        z=(2+9*interval(i,i+1)/N)/10
        g=R('3.16')*z-R('.53')
        K=A-a*z*z
        if K+2*d*g*z>0 and record('high',C*C+z*(g*(K+d*g*z)+J*z)): return True
        if N==128: return False
        return subdivide(2*i,N*2) and subdivide(2*i+1,N*2)
    return subdivide(0,1)
def tree(i,n,j,m,tail,depth=0):
    v=(532+31*interval(i,i+1)/n)/400
    y=((-88+10*interval(j,j+1)/m) if tail else (-84+148*interval(j,j+1)/m))/100
    if verify(v,y,tail):
        counts['tail' if tail else 'main']+=1
        return
    assert depth<9,(v,y)
    for di in (0,1):
        for dj in (0,1):
            tree(2*i+di,2*n,2*j+dj,2*m,tail,depth+1)
for tail in (False,True):
    m=40 if tail else 240
    for i in range(6):
        for j in range(m): tree(i,6,j,m,tail)
for tag,v in sorted(lowest.items()): print(tag,v.str(15))
print('leaves',counts['main'],counts['tail'])
print('REAL-OK')
