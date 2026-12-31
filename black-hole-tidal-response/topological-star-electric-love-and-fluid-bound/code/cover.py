"""Interval proof for the complete real parameter segment, via two analytic determinants."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
from balls import *
import time
TILES=(1,12,25,40,52,62,70,76,80)
def cheb(samples,angles,n):
    co=[]
    for k in range(n):
        co.append(sum(v*(k*u).cos_pi() for v,u in zip(samples,angles))*(1 if k==0 else 2)/n)
    return co
def bounds(co,rem):
    return sum(k*k*a.abs_upper() for k,a in enumerate(co)),rem.abs_upper()
def evalp(co,ctrl,x,dx):
    a=b=z0
    for v in co[:0:-1]:
        a,b=v+2*x*a-b,a
    deriv,err=ctrl
    return co[0]+x*a-b+A(0,1)*(dx*deriv+err)
def tile(lo,hi,M,edge=88):
    mid=rat(lo+hi,200)
    rad=rat(hi-lo,200)
    q=rad/(2*rat(edge-hi,100))
    n=48
    while not (2*M[0]*q**n<rat(1,10**10) and 2*M[1]*q**n<rat(1,10**10)): n+=4
    N=260 if hi<=52 else 420 if hi<=70 else 580
    angles=[rat(2*i+1,2*n) for i in range(n)]
    if edge==95:N=1700
    vals=[love(mid+rad*u.cos_pi(),N,rat(55,100),rat(93 if edge==88 else 96,100),raw=True) for u in angles]
    P,Q=[cheb(v,angles,n) for v in zip(*vals)]
    pc,qc=[bounds(c,2*m*q**n) for c,m in zip((P,Q),M)]
    todo=[(z0,A(1),0)]
    count=0
    total=0
    low=high=None
    while todo:
        x,dx,d=todo.pop()
        assert d<25
        den=evalp(Q,qc,x,dx)
        num=evalp(P,pc,x,dx)
        s=mid+rad*(x+A(0,1)*dx)
        ratio=num/den/(s*s)
        if den<0 and num<0 and ratio>rat(17,100) and ratio<rat(28,100):
            count+=1
            total+=dx
            low=ratio.lower() if low is None else low.min(ratio.lower())
            high=ratio.upper() if high is None else high.max(ratio.upper())
        else:
            todo.extend([(x+sgn*dx/2,dx/2,d+1) for sgn in (-1,1)])
    assert total==1
    print('tile',lo,hi,'/100 nodes',n,'N',N,'pieces',count,'K/s^2 bounds',low.str(9),high.str(9),'OK',flush=True)
def points():
    for a in [1,10,20,30,40,50,60,70,75,80,85,90]:
        s=rat(a,100)
        N=700 if a<=80 else 1550
        v=love(s,N,rat(55,100),rat(93 if a<=80 else 96,100))
        u=love(s,N,rat(57,100),rat(93 if a<=80 else 96,100))
        assert u.overlaps(v) and v.rad()<rat(1,10**24)
        print('point',a,'/100 K',v.str(28),'ln(mu*/b)',(20*v/(3*s*s)).str(18),'second match OK',flush=True)
if __name__=='__main__':
    ctx.prec=int(sys.argv[1])
    print(sys.argv[2] if len(sys.argv)>2 else "local",platform.machine(),flint.__version__,'bits',ctx.prec,'threads',ctx.threads,flush=True)
    M=love(rat(88,100),900,rat(55,100),rat(93,100),major=True)
    print("Cauchy bounds |s|<=0.88",*[m.str(10) for m in M],flush=True)
    for a,b in zip(TILES,TILES[1:]):tile(a,b,M)
    M=love(rat(95,100),3600,rat(55,100),rat(96,100),major=True)
    print("Cauchy bounds |s|<=0.95",*[m.str(10) for m in M],flush=True)
    for a,b in [(80,84),(84,87),(87,90)]:tile(a,b,M,95)
    points()
    print('PASS')

