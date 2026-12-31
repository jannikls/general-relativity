"""Supplemental 0.999 validation using the same primitives with adjusted parameters."""
from benchmarks import rows
import sys,blocked
from samples import *
ctx.prec=1550
a=C('.999')
factors=[]
base_advance=scatter.advance
scatter.advance=lambda *args:base_advance(*args,N=185)
base_horizon=scatter.horizon
scatter.horizon=lambda w,A,a,g:base_horizon(w,A,a,g,1500)
for n,N in [(6,14000),(5,110000)]:
    w,A,b,_=rows['.999',n,1]
    ctx.prec=128
    B=readrow(path(n)[-1])
    ctx.prec=1550
    z,h=center(B,a)
    X=points.refine(points.mode,[w.mid(),A.mid(),a],N,n,ep=False,steps=2)
    print(n,X[0].str(48),flush=True)
    F,G,*_=points.prove(points.mode,X,N,n,ep=False,h='1e-64' if n==5 else '1e-48',rho='1e-10')
    g=-G[0]/G[1]
    W,H=[u+box(R('1e-64' if n==5 else '1e-48')) for u in X[:2]]
    assert abs(W-z)<B[8] and abs(H-h-B[7]*(W-z))<B[9]
    print('root attached',W.str(35),H.str(35),flush=True)
    old=scatter.shoot
    scatter.shoot=lambda w,A,a,g,T,m:blocked.shoot(scatter,w,A,a,g,500,116)
    v=scatter.factor(W,H,a,g,True)
    scatter.shoot=old
    print('factor',v.str(27),'radius',v.rad().str(3),flush=True)
    assert v.rad()<R('1e-8') and abs(v-b)<R('1e-8')
    factors.append(v)
print('sum',sum(factors).str(25),abs(sum(factors)).str(25))
