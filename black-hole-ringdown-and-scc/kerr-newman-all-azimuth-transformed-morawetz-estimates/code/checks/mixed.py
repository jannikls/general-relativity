"""Direct signed co-rotating bulk term from physical profile samples.
No Taylor jet, no compact formula for hx. Read the audit binary only as data."""
from decimal import Decimal as D, getcontext
from itertools import product
from random import Random
from subprocess import check_output
import sys
getcontext().prec=150
u=65536
rng=Random(4371)
def require(cond,what):
    if not cond: raise ValueError(what)
def cases():
    yield (2,u//8,u//2,0)
    yield (2,u//8,u//2,4*u)
    yield (3,u//4,u//2,u//2)
    yield (1,u//16,8*u,0)
    for region in [1,2,3]:
        for idx in range(80):
            z=rng.randint(1,u//8)
            S=rng.randint(1,(8 if region==1 else 1)*u-1)
            t=rng.randint(1,(4 if region==2 else 1)*u-1)
            if idx<4: z,S=1,idx+1
            if idx%9==0 and region!=3: t=0
            yield region,z,S,t
def read(binary,items):
    output=check_output([binary],input=''.join('%s %s %s %s\n'%t for t in items),text=True)
    parsed=[list(map(D,line.split())) for line in output.splitlines()]
    require(len(parsed)==len(items) and all(len(row)==10 for row in parsed),'bad output')
    return parsed
def trial(case,row,prelim):
    region,i,s,t=case
    zeta,d,k=(D(n)/u for n in (i,s,t))
    if region==1:
        x=1/zeta
        d*=zeta
    elif region==2:
        x=1/(d*zeta)
        k*=zeta
    else:
        x=1/(d*zeta*k)
    q=1-d
    a=(d*(1-k)).sqrt()
    R=d*k*x*x+2*(1+d)*x+4
    left,right=D(1),D(2)
    # Strictly increasing equation for the optical radius.
    for _ in range(390):
        r=(left+right)/2
        if d*k*r**3+(1+d+d*k)*r**2<4: left=r
        else: right=r
    def tilt(y):
        return q*(1-k)/(4+2*d*(y-r)**2/(y+r))
    shift=(x-r)/(x+r)
    profile=shift*(1+shift/5)*(1+q*(1-k)/4-tilt(x))
    eps=D('1e-36')
    H=profile*(tilt(x*(1+eps))-tilt(x*(1-eps)))/(2*eps)
    require(H<0,'expected negative drift')
    factor=d*x if region==1 else D(1)
    Q=q.sqrt()
    rel=[]
    for j,w in [(1,D(1)/8),(6,D(1)/4),(10**7,D('1e-9'))]:
        amp=abs(shift)*factor*(2*Q*a*w/d)
        direct=-2*j*a*w*x*H
        cost=j*amp*Q*abs(shift)*row[4]
        old=j*amp*Q*abs(shift)*prelim[4]
        err=abs(1-cost/direct)
        require(err<D('1e-48'),(case,direct,cost,err))
        ratio=direct/old
        gain=-H*R*w*w
        require(row[3]*amp**2<=gain*(1+D('1e-48')),'overstated gain')
        rel.append(err)
    return max(rel),float(ratio)
items=list(cases())
errors=[]
for idx,(case,row,old) in enumerate(zip(items,read('./good',items),read('./historical',items))):
    err,ratio=trial(case,row,old)
    errors.append(err)
    if idx<4 or idx%80==4: print(case,'direct divided by preliminary charge',ratio,'error',float(err))
print(len(errors),'points',3*len(errors),'comparisons, worst relative error',float(max(errors)))
