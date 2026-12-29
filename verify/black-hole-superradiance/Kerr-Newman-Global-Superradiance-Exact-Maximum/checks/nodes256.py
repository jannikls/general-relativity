if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Recalculate the accuracy of all supplied frequency proposals from infinite tails."""
from disks256 import *
from pathlib import Path

P=Path(__file__).resolve().parent
M=P.parent/'peak'
sizes=(42,32,11)
def residual(b,u,c,w,N=6200,depth=7):
    assert abs(w-moving(u))<r0
    data=coeffs(C(b),C(u),C(c),w,depth)
    B,E,F,S,V=data
    z,r=start(data,N)
    U=1+B+E+S
    for n in range(N-1,0,-1):
        alpha=(n+1)*(n+B)
        center=2*n*n+n*U-V-alpha*z
        spread=abs(alpha)*r
        # Exact inversion of a circular disk rather than a derivative or rectangular quotient bound.
        norm=center.real**2+center.imag**2-spread**2
        assert norm>0
        coef=(n*(n+E)+F)/norm
        t=coef*center.conjugate()
        r=(abs(coef)*spread+t.rad()).upper()
        z=t.mid()
    return ((abs(V+B*z)+abs(B)*r)*2*r0/R('.015')).upper()
def probe(row):
    idx,x,y=row
    i,j=divmod(idx,352)
    j,k=divmod(j,11)
    b,u,c=[R(m)+R(h)*(R(2*t+1)/(2*n)).cos_pi() for m,h,t,n in zip(
        ('.082','.4489','.001'),('.01','.0035','.001'),(i,j,k),sizes)]
    w=C(R(43)/100+R(x)/10**21,R(y)/10**22)
    err=residual(b,u,c,w)
    paid=err+abs(w.imag-R((y+50)//100)/10**20)
    assert err<R('8.80e-21') and paid<R('1.327e-20'),(idx,paid)
    return idx,str(err.upper()),str(paid.upper())
def rows():
    val=[tuple(map(int,t.split())) for t in (M/'nodes.txt').read_text().splitlines()]
    assert list(range(14784))==[a for a,b,c in val]
    return val
def seed():
    x,y,a,u=map(R,(P.parent/'peak/max1.seed').read_text().split())
    err=residual((1-a*a).sqrt(),u,R(0),C(x,y),52000,17)
    assert err<R('1e-59')
    print('Kerr seed distance <=',err)
if __name__=='__main__':
    import os
    from concurrent.futures import ProcessPoolExecutor
    nworkers=int(os.environ.get('KN_JOBS','1'))
    assert 1<=nworkers<=16
    print('prec',ctx.prec)
    seed()
    data=rows()
    if sys.argv[1:]:data=[data[int(i)] for i in sys.argv[1:]]
    with ProcessPoolExecutor(nworkers) as pool:
        a,b=zero,zero
        for n,(i,v,t) in enumerate(pool.map(probe,data,chunksize=20),1):
            a=a.max(R(v));b=b.max(R(t))
            if n%1024==0 or n==len(data):print(n,'nodes, max root & height errors',a.str(12),b.str(12),flush=True)
