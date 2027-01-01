if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Finite-d Acb checks in both contributing positive-m sectors."""
from loc import *
ctx.threads=1
def check(d,l,m,s):
    d,l,s=map(arb,[d,l,s])
    a=l/(1-l*l).sqrt()
    R=solve_all(d,a,m,s,3)
    v=[]
    for c in [None,1,0]:
        g,h=gam(R,c)
        e=R['p']*(g-h/(1-(-2*R['Zz']).exp()))/(4*R['Am']*d**9)
        v.append(e.str(20,radius=False))
    print(ctx.prec,float(d),float(l),m,float(s),*v,flush=True)
for args in [('.002','.69',1,'1.2'),('.002','.69',2,'1.6'),('.01','.73',1,'1.3'),('.01','.73',2,'1.8')]:
    check(*args)
