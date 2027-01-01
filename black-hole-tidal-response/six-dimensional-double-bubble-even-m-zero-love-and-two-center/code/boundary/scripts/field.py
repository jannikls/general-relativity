"""Small fraction field for exact bivariate polynomial identities. No evaluation grid."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq as Q, fmpq_mpoly_ctx
R=fmpq_mpoly_ctx.get(('x','y'))
X,Y=R.gens()
one=X**0
class Fr:
    __slots__=('a','b')
    def __init__(self,a,b=one):
        if not b: raise ZeroDivisionError
        if not a:
            self.a,self.b=0*X,one
            return
        a=one*a
        if b!=one:
            g=a.gcd(b)
            if g!=one: a,b=a/g,b/g
            h=1/b.leading_coefficient()
            a,b=a*h,b*h
        self.a,self.b=a,b
    def __bool__(self): return bool(self.a)
    def __repr__(self): return str(self.a) if self.b==one else '(%s)/(%s)'%(self.a,self.b)
    def __neg__(self): return Fr(-self.a,self.b)
    def __add__(s,t):
        if not isinstance(t,Fr): t=Fr(t)
        if not s: return t
        if not t: return s
        if s.b==t.b: return Fr(s.a+t.a,s.b)
        return Fr(s.a*t.b+t.a*s.b,s.b*t.b)
    __radd__=__add__
    def __sub__(s,t): return s+(-t)
    def __rsub__(s,t): return -s+t
    def __mul__(s,t):
        if not isinstance(t,Fr): return Fr(s.a*t,s.b)
        if not s or not t: return zero
        return Fr(s.a*t.a,s.b*t.b)
    __rmul__=__mul__
    def __pow__(s,n):
        if n<0: return Fr(s.b**(-n),s.a**(-n))
        return Fr(s.a**n,s.b**n)
    def __truediv__(s,t): return s*(t**-1 if isinstance(t,Fr) else 1/Q(t))
    def __rtruediv__(s,t): return s**-1*t
    def __eq__(s,t): return not (s-t)
    def diff(s,i):
        if not s: return zero
        return Fr(s.a.derivative(i)*s.b-s.b.derivative(i)*s.a,s.b**2)
    def flip(s): return Fr(s.a.compose(Y,X),s.b.compose(Y,X))
zero=Fr(0)
x,y=Fr(X),Fr(Y)
