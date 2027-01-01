"""Small exact field over a FLINT polynomial ring. One ring per process."""
if not __debug__: raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq_mpoly_ctx,fmpq as Q,ctx
ctx.threads=1
def variables(*names):
    global ring,unit
    ring=fmpq_mpoly_ctx.get(list(names))
    unit=ring.constant(1)
    return list(map(R,ring.gens()))
class R:
    def __init__(self,x=0,b=None):
        if isinstance(x,R):
            self.a,self.b=x.a,x.b
            return
        a=x*unit
        if b is None or b==unit:self.a,self.b=a,unit
        else:
            if not b: raise ZeroDivisionError
            h=a.gcd(b)
            self.a,self.b=a/h,b/h
    def __bool__(self):return bool(self.a)
    def __neg__(self):return R(-self.a,self.b)
    def __add__(self,w):
        w=R(w)
        if not w:return self
        if not self:return w
        if self.b==w.b:return R(self.a+w.a,self.b)
        return R(self.a*w.b+w.a*self.b,self.b*w.b)
    __radd__=__add__
    def __sub__(self,w):return self+(-w)
    def __rsub__(self,w):return (-self)+w
    def __mul__(self,w):
        w=R(w)
        if not w or not self:return R()
        return R(self.a*w.a,self.b*w.b)
    __rmul__=__mul__
    def __pow__(self,n):
        return R(self.a**n,self.b**n) if n>=0 else R(self.b**(-n),self.a**(-n))
    def __truediv__(self,w):return self*R(w)**-1
    def __rtruediv__(self,w):return self**-1*w
    def diff(self,i):
        return R(self.a.derivative(i)*self.b-self.b.derivative(i)*self.a,self.b**2)
    def __repr__(self):return f'({self.a})/({self.b})'
