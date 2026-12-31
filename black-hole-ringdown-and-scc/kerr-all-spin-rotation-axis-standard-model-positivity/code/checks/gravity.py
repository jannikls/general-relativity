"""Independent spin-2 spectral check. Read the six sets of claims, no target imports.
Use two enclosures per c interval. NumPy only supplies trial vectors and cuts."""
import sys
from pathlib import Path
from fractions import Fraction as R
import numpy as np
from flint import arb as A, ctx
if not __debug__: raise SystemExit("use ordinary Python")
ctx.prec=224
def ball(q): return A(q.numerator)/q.denominator
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def length(x): return dot(x,x).sqrt()
def residual(x,v):
    mu=dot(x,v)
    return mu,length([a-mu*b for a,b in zip(x,v)])
def setup(n):
    dim=n+2
    ell=[A(i+2) for i in range(dim)]
    mass=[l*(l+1) for l in ell]
    pole=[(l+A(1)/2).sqrt() for l in ell]
    diag=[4/x for x in mass]
    off=[A(0)]+[(l*l-4)/(l*(4*l*l-1).sqrt()) for l in ell[1:]]
    def X(i,j):
        if i==j:return diag[i]
        if abs(i-j)==1:return off[max(i,j)]
        return A(0)
    # Qhat = D + c B + c^2 C
    B=[];C=[]
    for j in range(n):
        for i in range(max(j-2,0),j+3):
            B.append((i,j,2*int(i==j)-4*X(i,j)))
            C.append((i,j,int(i==j)-sum(X(i,k)*X(k,j) for k in range(max(j-1,0),j+2))))
    return mass,pole,B,C

def check(lo,hi,model,claims,ground):
    D,pole,B,C=model
    n=len(pole)-2
    c=ball((lo+hi)/2)
    width=ball((hi-lo)/2)
    drift=width*(6+2*ball(hi))
    spill=c*c+4*c
    H={(i,j):int(i==j)*D[i]+c*(b+c*g) for (i,j,b),(_,_,g) in zip(B,C)}
    proposal=np.zeros((n,n))
    for (i,j),v in H.items():
        if i<n:proposal[i,j]=float(v)
    ev,U=np.linalg.eigh(proposal)
    def inertia(cut,penalty):
        d=[H[i,i]-cut-(penalty if i>=n-2 else 0) for i in range(n)]
        e=[H[i,i+1] for i in range(n-1)]
        neg=0
        for i in range(n):
            t=d[i]
            assert t>0 or t<0
            neg+=int(t<0)
            if i+1<n:d[i+1]-=e[i]**2/t
            if i+2<n:
                a=H[i,i+2]
                d[i+2]-=a*a/t
                e[i+1]-=a*e[i]/t
        return neg
    lower=[];upper=[]
    count=1 if ground else 16
    for j in range(count+1):
        m=A(float(ev[j]));tol=A('1e-8')
        assert D[n]-2*c-spill>m+tol
        assert inertia(m-tol,spill)==j and inertia(m+tol,0)==j+1
        lower.append(m-tol-drift)
        upper.append(m+tol+drift)
    if not ground:assert lower[-1]>=claims[-1]
    def apply(mat,v):
        r=[A(0) for _ in range(n+2)]
        for i,k,a in mat:r[i]+=a*v[k]
        return r
    for j in range(count):
        v=[A(float(x)) for x in U[:,j]]+[A(0),A(0)]
        nv=length(v);v=[t/nv for t in v]
        b,g=apply(B,v),apply(C,v)
        m,r=residual([d*x+c*(y+c*z) for d,x,y,z in zip(D,v,b,g)],v)
        m1,radiusOne=residual([y+2*c*z for y,z in zip(b,g)],v)
        m2,r2=residual(g,v)
        # 0 <= I-X^2 <= I, so no negative second-order Rayleigh term.
        r+=width*(radiusOne+width*r2)
        low=m-width*abs(m1);high=m+width*abs(m1)+width**2*abs(m2)
        gap=lower[j+1]-high
        if j:gap=min(gap,low-upper[j-1])
        assert r<gap
        t=r/gap
        L=A(float(max(2*float(c)+2,.8*ev[j])))
        error=((L+A('.4732'))/2).sqrt()/L*(r+(high+L+2*ball(hi)-A(15)/4)*t)
        p=abs(dot(v,pole))
        if ground:
            assert low-r*r/gap>=claims[0] and high<=claims[1],(lo,low-r*r/gap,high,claims)
            assert p>error and (p-error)**2/(2*ball(hi))>=claims[2],(lo,p,error,claims)
        else:
            assert max(lower[j],low-r)>=claims[2*j],(lo,j,'energy')
            assert (p+error)**2/(2*ball(lo)*(1-t*t))<=claims[2*j+1],(lo,j,'mass')
def records(path,names):
    return [list(map(R,line.split()[:5 if names[0]=='ang0' else 35])) for name in names
            for line in (path/(name+'.txt')).read_text().splitlines()]
models={n:setup(n) for n in (54,86)}
dirs=[Path('logs')/h/b for h in ('arm','linuxA','linuxB') for b in ('256','512')]
for ground,names,num,first,last in [(True,('ang0','angx0'),747,R('0.2'),40),(False,('excA0','excB0'),733,R('.55'),R('12.43468'))]:
    tables=[records(d,names) for d in dirs]
    assert all(len(tab)==num for tab in tables)
    for i,rec in enumerate(zip(*tables)):
        lo,hi=rec[0][:2]
        assert first==lo<hi and all(x[:2]==[lo,hi] and len(x)==(5 if ground else 35) for x in rec)
        first=hi
        claims=[ball((max if k%2==0 else min)(values)) for k,values in enumerate(list(zip(*rec))[2:])]
        mid=(lo+hi)/2
        for a,b in [(lo,mid),(mid,hi)]:check(a,b,models[54 if hi<=12.5 else 86],claims,ground)
        if i%100==99: print(names[0],i+1,flush=True)
    assert first==last
    print(names,num,'cells passed at both halves for all six sets')
print('GRAVITY_ANGULAR_OK')
