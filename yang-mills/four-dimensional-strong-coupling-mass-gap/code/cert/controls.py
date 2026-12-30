"""Independent integer tensor-series, group-ring and geometric checks."""
from fractions import Fraction as Q
import math,re
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from collections import Counter,defaultdict
def dim(n,p,q):return p+1 if n==2 else (p+1)*(q+1)*(p+q+2)//2
def powers(n,b,k,limit=12):
    # Horner form, constant denominator (N' denominator b)^k k!
    M=b.denominator*(2 if n==2 else 6)
    d=1
    v={(0,0):1}
    for l in range(1,k+1):
        a=defaultdict(int)
        for (i,j),val in v.items():
            for x,y in ([(1,0),(-1,0)] if n==2 else [(1,0),(-1,0),(0,1),(0,-1),(-1,1),(1,-1)]):
                if i+x>=0 and j+y>=0:a[i+x,j+y]+=b.numerator*val
        d*=M*l
        # Here we need the forward Taylor form. Accumulate all powers separately.
        if l==1:S={(0,0):1}
        S={r:z*(M*l) for r,z in S.items()}
        for r,z in a.items():S[r]=S.get(r,0)+z
        v=a
    err=b**(k+1)/math.factorial(k+1)/(1-b/(k+2))
    return {r:Q(z,d) for r,z in S.items() if sum(r)<=limit},err

def logtest(q):
    # -log q by log(1/q) = 2 atanh((1-q)/(1+q))
    y=(1-q)/(1+q); z=y; s=0; d=10**65
    for i in range(800):
        s+=int(z*d/(2*i+1))
        z=Q(int(z*y*y*d),d)
    assert 0<y<Q(91,100) and y**1601/(1-y*y)<Q(1,d)
    return 2*Q(s,d)

def mul(a,b):
    v=defaultdict(int)
    for (i,j),x in a.items():
        for (k,l),y in b.items():v[i+k,j+l]+=x*y
    return {k:x for k,x in v.items() if x}
def add(a,b,t=1):
    a=a.copy()
    for r,v in b.items():a[r]=a.get(r,0)+t*v
    return {k:x for k,x in a.items() if x}
@lru_cache(None)
def char(n,p,q):
    if min(p,q)<0:return {}
    if p+q==0:return {(0,0):1}
    if p==0:return {(-x,-y):z for (x,y),z in char(n,q,0).items()}
    fund={(1,0):1,(-1,0):1} if n==2 else {(1,0):1,(0,1):1,(-1,-1):1}
    r=mul(fund,char(n,p-1,q))
    if n==2:return add(r,char(n,p-2,0),-1)
    return add(add(r,char(n,p-2,q+1),-1),char(n,p-1,q-1),-1)
def readball(s):
    l,h,d=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s).groups())
    return Q(l,10**d),Q(h,10**d)
