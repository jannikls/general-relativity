import sys
if not __debug__:
    raise RuntimeError("Proof requires assertions. Optimization forbidden.")
sys.dont_write_bytecode=True
import flint
assert flint.__version__=='0.9.0'
from flint import arb as B, arb_poly as P, arb_mat as Mat, ctx
ctx.prec=680
from flint import arb_series as S
def norm(p):
    return sum(map(abs,p.coeffs()),B(0)).upper()
class Tail:
    # polynomial through order N plus an l1 bound on all higher coefficients
    def __init__(self,p,e=0):
        self.p=p if isinstance(p,P) else P([p])
        self.e=B(e)
    def __neg__(self):return Tail(-self.p,self.e)
    def __add__(a,b):
        if isinstance(b,Tail):return Tail(a.p+b.p,a.e+b.e)
        if not isinstance(b,(int,B)):return NotImplemented
        return Tail(a.p+b,a.e)
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,Tail):
            if isinstance(b,(int,B)):return Tail(a.p*b,a.e*abs(b))
            return NotImplemented
        p=a.p*b.p
        return Tail(p.truncate(N+1),norm(p.right_shift(N+1))+a.e*(norm(b.p)+b.e)+norm(a.p)*b.e)
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,Tail):return a*(B(1)/b)
        gap=abs(b.p[0])-norm(b.p.right_shift(1))-b.e
        if not gap>0: raise ValueError(('denominator',gap.str(6)))
        q=P((S(a.p.coeffs())/S(b.p.coeffs())).coeffs())
        return Tail(q,(a.e+norm((q*b.p).right_shift(N+1))+norm(q)*b.e)/gap)
    def __rtruediv__(a,b):return Tail(b)/a
    def __pow__(a,n):
        return Tail(1) if n==0 else a if n==1 else (a*a)**(n//2)*(a if n%2 else 1)

class Jet:
    # actual first and second derivatives
    def __init__(self,v,b=0,c=0):self.v,self.b,self.c=v,b,c
    def __neg__(a):return Jet(-a.v,-a.b,-a.c)
    def __add__(a,b):
        if isinstance(b,Jet):return Jet(a.v+b.v,a.b+b.b,a.c+b.c)
        return Jet(a.v+b,a.b,a.c)
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if isinstance(b,Jet):return Jet(a.v*b.v,a.b*b.v+a.v*b.b,a.c*b.v+2*a.b*b.b+a.v*b.c)
        return Jet(a.v*b,a.b*b,a.c*b)
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,Jet):return Jet(a.v/b,a.b/b,a.c/b)
        t=a.v/b.v
        d=(a.b-t*b.b)/b.v
        return Jet(t,d,(a.c-t*b.c-2*d*b.b)/b.v)
    def __rtruediv__(a,b):return Jet(b)/a
    def __pow__(a,n):
        return Jet(1) if n==0 else a if n==1 else (a*a)**(n//2)*(a if n%2 else 1)
    def flat(a):return [a.v,a.b,a.c]

def jac(f,x,y):
    # polynomial coefficient trick via first-order series
    ctx.cap=2
    return Mat([[v[1] for v in f(S([x]),[S([a,int(i==j)]) for i,a in enumerate(y)])] for j in range(len(y))]).transpose()

def step(f,x,h,y,n,weights,tol=None,validate=True):
    # x dy/dx = f(x,y), x=0 requires exact compatible data
    global N
    N=n
    m=len(y)
    a=[[u] for u in y]
    singular=x.is_zero()
    if singular:
        assert all(0 in u for u in f(x,y))
        j=jac(f,x,y)
        if validate:assert all(a>0 for a in j.charpoly()(P([1,1])).coeffs())
        eye=Mat(m,m,[int(i%(m+1)==0) for i in range(m*m)])
    for k in range(1,N+1):
        ctx.cap=k+1 if singular else k
        t=S([x,h])
        b=f(t,[S(z) for z in a])
        if singular:
            c=(eye*k-j).solve(Mat(m,1,[u[k] for u in b])).entries()
        else:
            c=[(h*(u[k-1]-(k-1)*z[-1]))/(x*k) for u,z in zip(b,a)]
        for z,v in zip(a,c):z.append(v)
    p=list(map(P,a))
    if not validate:return [u(1).mid() for u in p],None
    ctx.cap=N+1
    t=Tail(P([x,h]))
    # regular: (x+h*t) Y_t = h F. bound the high coefficients of F/tau via division
    if tol is None:tol=max((abs(z[-1])/w).upper() for z,w in zip(a,weights))*4+B('1e-184')
    for loop in range(7):
        e=[tol*w for w in weights]
        Y=[Tail(u,E) for u,E in zip(p,e)]
        F=f(t,Y)
        if singular:need=[u.e/(N+1) for u in F]
        else:
            # tail of F/(x+h*t) starts at order N in the derivative
            Q=[u*h/t for u in F]
            need=[(abs(u.p[N])+u.e)/(N+1) for u in Q]
        ratio=max((u/v).upper() for u,v in zip(need,e))
        if ratio<1:break
        tol*=ratio*2
    else:raise ValueError(('tail',ratio.str(6),tol.str(6)))
    return [u(1)+B(0,E) for u,E in zip(p,e)],Y
