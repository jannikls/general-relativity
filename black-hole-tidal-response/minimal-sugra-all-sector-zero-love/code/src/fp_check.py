"""Exact finite parts and comparison with supplied coarse bounds."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
from moments import *
ctx.prec=256
for l,m,p in [(1,1,[1]),(2,1,[0,1]),(3,3,[1]),(3,1,[Q(-1,5),0,1])]:
    P={(l,k,0):Q(c) for k,c in enumerate(p) if c}
    if l>1:
        for (_,k,a),c in list(P.items()):
            P[l-2,k,a]=-c*Q(4*l*(l-1)+m*m,4*(4*l-2))
    E=[Q(0)]*3
    for (n,k,a),c in P.items():
        for (r,j,b),d in op(P,m).items():
            for i,z in enumerate(exact(n+r,k+j,m-1,a+b)):
                E[i]+=c*d*z
    assert E[1:]==[0,0]
    print('FP',l,m,E[0])
    if (l,m)==(3,3):assert E[0]==Q(-2673,224000)
    if (l,m)==(3,1):assert E[0]==Q(151,2016000)
    if (l,m)==(1,1):assert E[0]==0
    if (l,m)==(2,1):assert E[0]==Q(-23,11520)
    lo,hi=odd(l,m,5)
    if l==1:
        orig=9/(2*(184+9*arb.pi()**2))
        print('original lower bound',orig)
        assert lo>orig
    if l==2:
        assert lo>arb('-0.001498') and hi<arb('-0.000914')
        print('k2 lower',16*lo,'upper',16*hi,'energy upper',4*hi/3-E[0])
        assert 4*hi/3-E[0]<arb('0.00078')
