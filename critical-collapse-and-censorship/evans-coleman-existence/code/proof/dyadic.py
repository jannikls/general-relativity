"""Directed fixed-point intervals. Only Python integers, no native numerics package."""
from fractions import Fraction
from math import isqrt
from decimal import Decimal
bits=400
S=1<<bits
class B:
    __slots__=('l','h')
    def __init__(self,x=0,e=0):
        if isinstance(x,B): self.l,self.h=x.l,x.h
        elif isinstance(x,int): self.l=self.h=x*S
        else:
            f=Fraction(x)*S
            self.l,self.h=int(f//1),int(-(-f//1))
        if e!=0:
            r=abs(B(e)).h
            self.l-=r
            self.h+=r
    @staticmethod
    def raw(l,h):
        assert l<=h
        a=B.__new__(B)
        a.l,a.h=l,h
        return a
    def __neg__(a):return B.raw(-a.h,-a.l)
    def __add__(a,b):
        if isinstance(b,int): b=B(b)
        if not isinstance(b,B):return NotImplemented
        return B.raw(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if isinstance(b,int):return B.raw(min(a.l*b,a.h*b),max(a.l*b,a.h*b))
        if not isinstance(b,B):return NotImplemented
        v=(a.l*b.l,a.h*b.l,a.l*b.h,a.h*b.h)
        return B.raw(min(v)>>bits,-(-max(v)>>bits))
    __rmul__=__mul__
    def __truediv__(a,b):
        if isinstance(b,int): b=B(b)
        if not isinstance(b,B):return NotImplemented
        if b.h<0:return (-a)/(-b)
        assert b.l>0
        return B.raw((a.l*S)//(b.l if a.l<0 else b.h),
                     -((-a.h*S)//(b.h if a.h<0 else b.l)))
    def __rtruediv__(a,b):return B(b)/a
    def __pow__(a,j):
        assert j>=0
        if j==0:return B(1)
        if j==1:return a
        return (a*a)**(j//2)*(a if j%2 else 1)
    def sqrt(a):return B.raw(isqrt(a.l*S),isqrt(a.h*S)+1)
    def exp(a):
        assert abs(a)<4
        z=B(1)
        for k in range(160,0,-1):z=1+z*a/k
        return B(z,B('1e-110')) # 55*4^161/161!
    def upper(a):return B.raw(a.h,a.h)
    def lower(a):return B.raw(a.l,a.l)
    def __abs__(a):return a if a.l>=0 else -a if a.h<0 else B.raw(0,max(-a.l,a.h))
    def __lt__(a,b):return a.h<B(b).l
    def __gt__(a,b):return a.l>B(b).h
    def str(a,d=9):
        mid=f'{Decimal(a.l+a.h)/Decimal(2*S):.{d}g}'
        # Include the cost of formatting the midpoint.
        r=max(abs(Fraction(mid)-Fraction(k,S)) for k in (a.l,a.h))
        radius=Decimal(r.numerator)/Decimal(r.denominator)
        return mid+' +/- '+f'{radius*Decimal("1.002"):.4g}'
    def __repr__(a):return a.str()
    def __float__(a):return (a.l+a.h)/(2*S)
zero=B()
class P:
    def __init__(a,p):
        a.c=[w if isinstance(w,B) else B(w) for w in p]
    def __getitem__(a,i):return a.c[i] if 0<=i<len(a.c) else zero
    def coeffs(a):return a.c
    def __neg__(a):return P([-x for x in a.c])
    def __add__(a,b):
        if not isinstance(b,P):b=P([b])
        return P([a[i]+b[i] for i in range(max(len(a.c),len(b.c)))])
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,P):return P([x*b for x in a.c])
        if not a.c or not b.c:return P([])
        l=[0]*(len(a.c)+len(b.c)-1)
        h=l.copy()
        for i,x in enumerate(a.c):
            for j,y in enumerate(b.c,i):
                v=(x.l*y.l,x.h*y.l,x.l*y.h,x.h*y.h)
                l[j]+=min(v)
                h[j]+=max(v)
        return P([B.raw(x>>bits,-(-y>>bits)) for x,y in zip(l,h)])
    __rmul__=__mul__
    def right_shift(a,i):return P(a.c[i:])
    def truncate(a,i):return P(a.c[:i])
    def derivative(a):return P([x*i for i,x in enumerate(a.c) if i])
    def __call__(a,t):
        u=zero
        for v in reversed(a.c):u=u*t+v
        return u
def divide(a,b,n):
    q=[]
    for i in range(n+1):
        q.append((a[i]-sum((x*b[i-j] for j,x in enumerate(q)),zero))/b[0])
    return P(q)
class Mat:
    def __init__(a,r):a.v=[[B(x) for x in row] for row in r]
    def __getitem__(a,k):i,j=k;return a.v[i][j]
    def tolist(a):return a.v
    def transpose(a):return Mat(zip(*a.v))
    def __add__(a,b):return Mat([[x+y for x,y in zip(r,s,strict=True)] for r,s in zip(a.v,b.v,strict=True)])
    def __sub__(a,b):return a+(-1*b)
    def __mul__(a,b):
        if not isinstance(b,Mat):return Mat([[x*b for x in r] for r in a.v])
        return Mat([[sum((x*y for x,y in zip(r,s,strict=True)),zero) for s in zip(*b.v)] for r in a.v])
    __rmul__=__mul__
    def __truediv__(a,b):return a*(1/b)
    def entries(a):return sum(a.v,[])
