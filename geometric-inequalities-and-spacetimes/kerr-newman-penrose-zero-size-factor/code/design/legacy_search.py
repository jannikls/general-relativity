# Candidate search adapted from the initial family, never a proof input.
import sys,json
from flint import arb,fmpq,ctx
import numpy as np
ctx.prec=80
def q(s): a,_,b=str(s).partition('.'); return fmpq(int(a+b),10**len(b))
class Fam:
    def __init__(f,J):
        d=json.load(open(f'fam{J}.json'));f.J=q(J);x=[q(v) for v in d['x']];n=len(x)-1;f.S=[q(v) for v in d['S']];f.s=[q(repr(w['s'])) for w in d['w']]
        lr=[(arb(x[i+1])/arb(x[i])).log() for i in range(1,n)];f.h=[sum((arb(q(p))*l for p,l in zip(w['p'][1:],lr)),arb(fmpq(1,5000))) for w in d['w']]
        f.fs=np.array([float(w['s']) for w in d['w']]);f.fS=np.array([float(v) for v in d['S']]);f.fh=np.array([float(v) for v in f.h])
    def c(f,q2a,q2b,jb):
        """certified c valid for q^2 in [q2a,q2b], j<=jb"""
        A,B,j=float(q2a),float(q2b),float(jb);best=None
        g=lambda t:(t-np.sin(t)*np.cos(t))/np.sin(t)**2; H=lambda t:(t/np.sin(t))**2-1
        U=(np.arange(60)+.5)/60
        for N1 in np.arange(.6,1.46,.02):
            lo,hi=1e-3,3.13
            if 8*(j-A/2*g(hi))>N1*hi: continue
            for _ in range(30):
                m=(lo+hi)/2; lo,hi=(m,hi) if 8*(j-A/2*g(m))>N1*m else (lo,m)
            th=min(hi*1.0005+1e-5,3.135);S1=2*B*g(th)**2/H(th)
            if S1>f.fS[-1]: continue
            X=S1*np.append(U,1)**2;s=np.interp(X,f.fS,f.fs)
            if np.any(s*s>.994*2/(N1+X)): continue
            v=(3*U*U*2/3*(np.interp(X[:-1],f.fS,f.fs)**2-2*np.interp(X[:-1],f.fS,f.fh))).mean()
            if best is None or v>best[0]: best=(v,N1,th)
        if best is None: return None
        return round(best[1]*100),int(best[2]*10**6)+1
JT=['0.1','0.15','0.2','0.25','0.305','0.5']
F=[Fam(v) for v in JT]
QE=[0,2,5,10,20,35,60]+list(range(100,10001,100))
import math
for a,b in zip(QE,QE[1:]):
    jm=math.isqrt((10**8-a*a)*2500)+1
    for i,f in enumerate(F):
        jb=min(jm,int(f.J*10**6))
        print(a,b,i,jb,*f.c(fmpq(a,10000),fmpq(b,10000),fmpq(jb,10**6)))
        if jb==jm:break
