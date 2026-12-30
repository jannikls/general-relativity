from fusion import *
from array import array
def key(a,s,b,t,m=0):
    return (a,s,b,t,m) if m or (a,s)>=(b,t) else (b,t,a,s,m)
def states(N):
    for a in range(N+1):
        for s in range(a+1):
            for b in range(N-a+1):
                for t in range(b+1):
                    for i in range(min(3,b-t)+1):
                        for j in range(min(3-i,t)+1):
                            m=i+4*j
                            if m and a+b>9:continue
                            if m or (a,s)>=(b,t):yield (a,s,b,t,m)
@lru_cache(None)
def contact(n,b,z):
    if not b:return 0
    def allowed(i):
        d,r=divmod(i*n,b)
        return b*comb(d,2)+r*d<=min(comb(n,2)*2,comb(n,2)+n) and n*comb(i,2)<=min(comb(b,2)*2,comb(b,2)+b)
    return max(i for i in range(min(z,b)+1) if allowed(i))
H=(3,4,6,7)
class Rows:
 def __init__(self,w,p,h,q):
    self.w=w;self.p=p;self.h=h;self.q=q
 @lru_cache(None)
 def cap(self,S):
    a,s,b,t,m=S
    i,j=a+b-s-t,s+t
    return up(self.p[3]**(i-m%4)*self.h[3]**(j-m//4)*self.p[2]**(m%4)*self.h[2]**(m//4)*U,1000**(i+j))
 @lru_cache(None)
 def row(self,z,e,i,j,g):
    f=(1,)*g+(2,)*(i-g)+(3,)*j+(0,)*(z-i-j)
    out=Counter()
    for r in product(range(4),repeat=z):
        c=self.w[r.count(1),r.count(2),r.count(3)][e]
        if not c:continue
        miss=u=v=da=dh=0
        for a,b in zip(f,r):
            if a==0:
                da+=int(b>0);dh+=int(b==3)
            elif b==0:miss+=4 if a==3 else 1
            else:
                da-=1;dh-=int(a==3)
                if (a+b==3 and a!=3) or a==b==3:v+=1
                else:u+=1
        out[da,dh,u,v,miss]+=c
    return tuple(out.items())
 @lru_cache(None)
 def envelopes(self,k):
    a,s,b,t,u,v,m=k
    return tuple((key(a,s,b+u+v-z,t+l,m+u+v-z+3*l),z) for z in range(v+1) for l in range(u+v-z+1))
 def actions(self,S):
    a,s,b,t,m=S
    for A,F,B,G,mark in [(a,s,b,t,0),(b,t,a,s,m)]:
        for e,n,r in [(1,A-F,mark%4),(3,F,mark//4)]:
            if not n:continue
            if m and not r:continue
            z=2 if r else 3
            d=contact(r or n,B,z)
            yield [[((A-1,F-(e==3),B+da,G+dh,u,v,M),w)
                        for (da,dh,u,v,M),w in self.row(z,E,i,j,g)]
                        for i in range(min(B-G,d)+1) for j in range(min(G,d-i)+1)
                        for E in ([1] if e==1 else H) for g in range((i if E not in (3,6) else i//2)+1)]
    if not b and a-s>=2:
        yield [[((a-2,s,da,dh,u,v,0),w) for (da,dh,u,v),w in self.pair(1,g,d)]
                    for g in (1,2) for d in range(2 if a-s>3 else 3)]
 @lru_cache(None)
 def pair(self,e,g,d):
    @lru_cache(None)
    def single(a):
        v=Counter()
        for r in product(range(4),repeat=3):
            c=self.w[r.count(1),r.count(2),r.count(3)][a]
            if c:v[r[:d],3-d-r[d:].count(0),r[d:].count(3)]+=c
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
def optimize(O,N,niter=65):
    import numpy as np
    S=list(states(N))
    ss={s:i for i,s in enumerate(S)}
    cols=array('I');cost=array('d');start=array('I');target=array('I');arg=array('I')
    env={}
    for idx,s in enumerate(S[1:],1):
        for cases in O.actions(s):
            target.append(idx);arg.append(len(start))
            for row in cases:
                start.append(len(cost))
                for k,v in row:
                    cols.append(env.setdefault(k,len(env)));cost.append(v/U)
    a=array('I');d=array('d');e=array('I')
    for k in env:
        e.append(len(a))
        for t,z in O.envelopes(k):
            if t not in ss:t=key(*t[:4])
            a.append(ss.setdefault(t,len(ss)));d.append((O.q/1000)**z)
    start,arg,target,cols,cost,a,d,e=map(np.asarray,(start,arg,target,cols,cost,a,d,e))
    v=np.array([O.cap(s)/U for s in ss],dtype=float)
    print(len(v),len(cols),len(a),flush=True)
    for it in range(niter):
        mx=np.maximum.reduceat(v[a]*d,e)
        w=np.maximum.reduceat(np.add.reduceat(mx[cols]*cost,start),arg)
        np.minimum.at(v,target,w*1.0000001+1e-12)
    r=[min(O.cap(s),round(x*U*1.000000000001+20)) for x,s in zip(v,S)]
    return dict(zip(S,r))
