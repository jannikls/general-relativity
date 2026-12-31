"""An exact spectral residual and sign test for the non-axisymmetric normalization.
Run 'make' to propose a rational trial spinor. Plain invocation checks it using
only rational operations. No numerical eigensolver is trusted by the check.
"""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys
a,Q,w=F(11,40),F(24,25),F(7,4)
q=Q**2; D=1-q; k=D-a*a; C=3/(2*Q); z=-a*w
b=2*Q/D; beta=2*q/D; l=1+beta
assert 0<k and a*b*w<12
def add(*args):
    out=[F(0)]*max(map(len,args))
    for pol in args:
        for i,v in enumerate(pol):out[i]+=v
    return out
def mul(*args):
    p=[F(1)]
    for r in args:
        if not isinstance(r,list):r=[r]
        y=[F(0)]*(len(p)+len(r)-1)
        for i,u in enumerate(p):
            for j,v in enumerate(r):y[i+j]+=u*v
        p=y
    return p
def deriv(p):return [i*x for i,x in enumerate(p) if i]
s2=[1,0,-1];weight=[1,-2,1]
def jac(n,u,v):
    return add(*(mul(F(comb(n+u,i)*comb(n+v,n-i),2**n),
                     *([[-1,1]]*(n-i)+[[1,1]]*i)) for i in range(n+1)))
def norm(p,r):
    pol=mul(weight,add(mul(p,p),mul(s2,r,r)))
    return sum(2*pol[i]/(i+1) for i in range(0,len(pol),2))
def action(p,r,L):
    return (add(mul([-C-L,-z*b],p),mul(s2,deriv(r)),mul([-2,-4],r),mul(z*l,s2,r)),
            add(mul(-1,deriv(p)),mul(z*l,p),mul([C-L,z*b],r)))
if 'make' in sys.argv:
    import numpy as np
    from scipy.special import eval_jacobi,roots_legendre
    x,W=roots_legendre(64);W=W*(1-x)**2;S=1-x*x
    n=np.arange(19)[:,None]
    p=eval_jacobi(n,2,0,x)
    r=eval_jacobi(n[:-1],3,1,x)
    dp=np.vstack((0*x,(n[1:]+3)*r/2))
    t=np.sqrt((p*p)@W);v=np.sqrt((r*r)@(W*S))
    p=p/t[:,None];r=r/v[:,None];dp=dp/t[:,None]
    B=(r*(W*S))@(-dp+float(z*l)*p).T
    H=np.block([[(p*(W*(-float(C)-float(z*b)*x)))@p.T,B.T],
                [B,(r*(W*S*(float(C)+float(z*b)*x)))@r.T]])
    vals,vec=np.linalg.eigh(H)
    j=np.where(vals<0)[0][-1]
    print('proposal',vals[j])
    coeff=np.r_[vals[j],vec[:,j]/np.r_[t,v]]
    Path('trial.txt').write_text('\n'.join(str(round(x*10**14)) for x in coeff)+'\n')
def trial():
    vals=[F(int(x),10**14) for x in Path('trial.txt').read_text().split()]
    assert len(vals)==38
    p=add(*(mul(c,jac(i,2,0)) for i,c in enumerate(vals[1:20])))
    r=add(*(mul(c,jac(i,3,1)) for i,c in enumerate(vals[20:])))
    return vals[0],p,r
L,p,r=trial()
res=norm(*action(p,r,L))/norm(p,r)
print('lambda trial',L,'strict upper bound on residual squared sought: 4e-25')
print('squared quotient (display only)',float(res))
assert 0<=res<F(4,10**25)
# Simple rational interval arithmetic with exact endpoints.
class I:
    def __init__(self,a,b=None):self.lo=F(a);self.hi=F(a if b is None else b);assert self.lo<=self.hi
    def __add__(x,y):
        if not isinstance(y,I):y=I(y)
        return I(x.lo+y.lo,x.hi+y.hi)
    __radd__=__add__
    def __neg__(x):return I(-x.hi,-x.lo)
    def __sub__(x,y):return x+(-y)
    def __rsub__(x,y):return y+(-x)
    def __mul__(x,y):
        if not isinstance(y,I):y=I(y)
        a=[s*t for s in (x.lo,x.hi) for t in (y.lo,y.hi)]
        return I(min(a),max(a))
    __rmul__=__mul__
    def inv(x):
        assert x.lo*x.hi>0
        return I(1/x.hi,1/x.lo)
    def __truediv__(x,y):return x*(y.inv() if isinstance(y,I) else 1/F(y))
    def __rtruediv__(x,y):return y*x.inv()
B=1+a*a+a/w+2*k
lo,hi=F(1),F(2)
def cub(t):return k*t**3+B*t*t-4
assert cub(lo)<0<cub(hi)
for i in range(95):
    mid=(lo+hi)/2
    if cub(mid)<0:lo=mid
    else:hi=mid
X=I(lo,hi);shift=2*k*(X+2)*(X+2)+2
lam=I(L-F(1,10**6),L+F(1,10**6))
print('kappa',k,'ab omega',a*b*w,'x_mu approximately',float(lo))
# Enclose B(x)=omega^2 - V(x) at separated points. A down-up-down
# sequence forces at least two stationary points, with no derivative evaluation.
def value(x):
    x=F(x);y=x+2;T=D*x+2
    N=k*x*x+2*B*x+4*(B+1-k)+8/x+shift
    dl=(2*k*x*x+2*B*x-8/x)/N
    dll=(4*k*x*x+2*B*x+8/x)/N-dl*dl
    n=(1+x/y+dl)/4
    dn=(2*x/(y*y)+dll)/4
    g=(1-x/y+dl)/2
    p=(2*D*D*x**3+7*D*x**2+(3-D)**2*x-4*D)/(y*T**2)
    S=lam*lam-C*C-2*a*w*beta-(a*b*w)**2+shift*w*w-2*Q*lam/T+p
    return w*w-(S+(dn+n*n-g*n)*y/x)/N
vals=[]
for x in [F(1,100),2,2000,10**7]:
    H=value(x);vals.append(H)
    print('x',x,'floor/ceil times 1e10',H.lo*10**10//1,-((-H.hi*10**10)//1))
assert vals[0].lo>vals[1].hi and vals[1].hi<vals[2].lo and vals[2].lo>vals[3].hi
print('PASS exact residual and strict down-up-down')
