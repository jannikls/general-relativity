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

