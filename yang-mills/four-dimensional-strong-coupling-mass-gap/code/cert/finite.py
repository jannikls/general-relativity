from triality import *
from math import comb as C
def contact(n,b,z):
    if not b:return 0
    def allowed(i):
        d,r=divmod(i*n,b)
        return b*C(d,2)+r*d<=min(C(n,2)*2,C(n,2)+n) and n*C(i,2)<=min(C(b,2)*2,C(b,2)+b)
    return max(i for i in range(min(z,b)+1) if allowed(i))

from itertools import combinations_with_replacement as cwr
from collections import Counter
import json
from pathlib import Path
from array import array
def key(a,s,b,t,m=0):
    return (a,s,b,t,m) if m or (a,s)>=(b,t) else (b,t,a,s,m)
def states(N):
    for a in range(N+1):
        for s in range(a+1):
            for b in range(N-a+1):
                for t in range(b+1):
                    for m in [0]+([1] if b>t else [])+([2] if t else []):
                        if m and a+b>12:continue
                        if m or (a,s)>=(b,t):yield (a,s,b,t,m)
class Rows:
 def __init__(self,B,x,p,h,Q0):
    self.w=table(B,x);self.p=p;self.h=h;self.q=Q0
 @lru_cache(None)
 def cap(self,S):
    a,s,b,t,m=S
    i,j=a+b-s-t,s+t
    return up(self.p[5]**(i-(m==1))*self.h[5]**(j-(m==2))*[1,self.p[4],self.h[4]][m]*U,1000**(i+j))
 @lru_cache(None)
 def row(self,z,e,i,j,g):
    # i F contacts of which g are positive, j H. aggregate by effect
    f=(1,)*g+(2,)*(i-g)+(3,)*j+(0,)*(z-i-j)
    out=Counter()
    for r in product(range(4),repeat=z):
        c=self.w[r.count(1),r.count(2),r.count(3)][e]
        if not c:continue
        miss=0; u=v=da=dh=0
        for a,b in zip(f,r):
            if a==0:
                da+=int(b>0);dh+=int(b==3)
            elif b==0:miss=max(miss,1+(a==3))
            else:
                da-=1;dh-=int(a==3)
                if (a+b==3 and a!=3) or a==b==3:v+=1
                else:u+=1
        out[da,dh,u,v,miss]+=c
    return tuple((k,w) for k,w in out.items())
 @lru_cache(None)
 def envelopes(self,k):
    a,s,b,t,u,v,m=k
    return tuple((key(a,s,b+u+v-z,t+l, m or (2 if l else int(z<u+v))),z) for z in range(v+1) for l in range(u+v-z+1))
 def actions(self,S):
    a,s,b,t,m=S
    for A,F,B,G,mark in [(a,s,b,t,0),(b,t,a,s,m)]:
        for e,n in [(1,A-F),(3,F)]:
            if not n:continue
            for z in [5]+([4] if mark==1+(e==3) else []):
                d=contact(n if z==5 else 1,B,z)
                yield [[((A-1,F-(e==3),B+da,G+dh,u,v,M),w)
                        for (da,dh,u,v,M),w in self.row(z,E,i,j,g)]
                        for i in range(min(B-G,d)+1) for j in range(min(G,d-i)+1)
                        for E in ([1] if e==1 else [3,4]) for g in range((i if E!=3 else i//2)+1)]
    if not b and a>=2:
        for i,j in [(1,1),(1,3),(3,3)]:
            if a-s < (i==1)+(j==1) or s < (i==3)+(j==3):continue
            yield [[((a-2,s-(i==3)-(j==3),da,dh,u,v,0),w)
                    for (da,dh,u,v),w in self.pair(i,g,d)]
                    for g in ([1,2] if j==1 else [j]) for d in range(2 if (i==j==1 and a-s>3) or (i==j==3 and s>3) or (i!=j and max(a-s,s)>2) else 3)]
 @lru_cache(None)
 def pair(self,e,g,d):
    @lru_cache(None)
    def single(a):
        v=Counter()
        for r in product(range(4),repeat=5):
            c=max(self.w[r.count(1),r.count(2),r.count(3)][a:6 if a==3 else a+1])
            if c:v[r[:d],5-d-r[d:].count(0),r[d:].count(3)]+=c
        return v
    out=Counter()
    for (r,i,h),w in single(e).items():
        for (t,j,l),y in single(g).items():
            a=i+j;b=h+l;u=v=0
            for k,m in zip(r,t):
                if k*m:
                    if k+m==3 or k==m==3:v+=1
                    else:u+=1
                else:
                    a+=int(k+m>0);b+=int(k+m==3)
            out[a,b,u,v]+=w*y
    return tuple((k,up(w,U)) for k,w in out.items())
 def root(self,F):
    # first layer shared neighbor test
    @lru_cache(None)
    def single(e,shared):
        out=Counter()
        for r in product(range(4),repeat=5):
            c=max(self.w[r.count(1),r.count(2),r.count(3)][e:6 if e==3 else e+1])
            if c:
                v=r[shared:]
                out[len(v)-v.count(0),v.count(3),r[0] if shared else 0]+=c
        return out
    @lru_cache(None)
    def group(e,g):
        t=Counter()
        if not g:return {(a,s,0,0):w for (a,s,_),w in single(e,0).items()}
        for (a,s,i),w in single(e,1).items():
            for (b,h,j),y in single(g,1).items():
                if i*j:
                    v=int((i+j==3) or (i==j==3))
                    k=(a+b,s+h,1-v,v)
                else:k=(a+b+int(i+j>0),s+h+int(i+j==3),0,0)
                t[k]+=w*y
        return t
    @lru_cache(None)
    def layer(G):
        if not G:return {(0,0,0,0):1}
        D=Counter()
        for (a,s,u,v),w in layer(G[:-1]).items():
            for (b,t,i,j),y in group(*G[-1]).items():
                D[a+b,s+t,u+i,v+j]+=w*y
        return D
    # Two equal-length fundamental continuations. At most 7 of 25 (or
    # 2 of 24 distinct) pairs have ANY common remaining choice.
    simple=up(sum(w*F(key(a,t,0,0))
              for (a,t,u,v),w in self.pair(1,1,0)),U)
    delta=max(0,F(key(2,0,0,0))-simple)
    @lru_cache(None)
    def estimate(G):
        k=sum(1+bool(g) for e,g in G)
        V=0
        for (a,s,u,v),w in layer(G).items():
            V+=w*max(up(F(key(0,0,a+u+v-z,s+l))*self.q**z,1000**z) for z in range(v+1) for l in range(u+v-z+1))
        if k==2 and all(e!=3 and g!=3 for e,g in G):
            V-=delta*self.w[1,0,0][1]**2*(18 if len(G)==2 else 22)
        return up(V,U**k)
    W=[0]*64
    for r in product(range(4),repeat=6):
        w=self.w[r.count(1),r.count(2),r.count(3)][0]
        if not w or r.count(0)>=5:continue
        G=[]
        for i,j in [(0,1),(2,3),(4,6),(5,6)]:
            a,b=r[i],r[j] if j<6 else 0
            if not a+b:continue
            if not a*b:G.append((1 if a+b!=3 else 3,0))
            else:
                if a==2 or (a==3 and b==2):a,b=({1:2,2:1,3:3}[v] for v in (a,b))
                G.append((a,b) if a!=3 or b==3 else (b,a))
        W[sum(1<<j for j,t in enumerate(r) if t)]+=w*min(F(key(6-r.count(0),r.count(3),0,0)),estimate(tuple(sorted(G))))
    return sum(W),6*max(sum(v for i,v in enumerate(W) if i>>j&1) for j in range(6)),max(sum(v for i,v in enumerate(W) if not i&j) for j in range(64) if j.bit_count()==2),W
