if not __debug__: raise RuntimeError("Run without -O")
from kerr_3freq import *
from flint import acb, arb, ctx

def setup(n=50):
    mp.dps=n
    ctx.dps=2*n+40

def F(a,y,i=0):
    v=[acb(str(mp.re(t)),str(mp.im(t))) for t in (a,*y)]
    r=orbit(*v,(acb.sqrt,arb.pi(),acb.elliptic_k,acb.elliptic_pi,acb.elliptic_e))
    return r[i]

def real(v):
    assert v.is_finite()
    return mp.mpf(v.mid().str(mp.dps+3,radius=False))

def freq(a,y,i=0):
    return mp.matrix([real(t.real) for t in F(a,y,i)])

def jac(a,y,i=0):
    h=mp.mpf(10)**(-mp.dps//2-6)
    return mp.matrix([[real(t.imag)/h for t in F(a,[z+(1j*h if n==j else 0) for n,z in enumerate(y)],i)] for j in range(3)]).T

def fold(a,e,x,p):
    def f(p):return mp.det(jac(a,[p,e,x]))
    p=mp.findroot(f,(p,p+mp.mpf('1e-10')),tol=mp.mpf(10)**(-mp.dps+12))
    y=mp.matrix([p,e,x])
    J=jac(a,y)
    v=mp.lu_solve(mp.matrix([[J[i,j] for j in [0,2]] for i in [0,1]]),-J[:2,1])
    v=mp.matrix([v[0],1,v[1]])
    h=mp.mpf('1e-14')
    return p,(mp.det(jac(a,y+h*v))-mp.det(jac(a,y-h*v)))/(2*h),v
