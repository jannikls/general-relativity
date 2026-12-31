"""Taylor coefficients of x,c and nilpotent ε exp(i m φ), over Q radicals or Acb."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq as Q, acb,ctx
from math import gcd,isqrt
from functools import lru_cache
@lru_cache(None)
def root_pair(a,b):
    g=gcd(a,b)
    return a*b//(g*g),(-g if a<0 and b<0 else g)
class Radical:
    __slots__=('a',)
    def __init__(self,a):
        self.a=a if type(a)==dict else ({1:Q(a)} if a else {})
    def __add__(self,b):
        if type(b)!=Radical:
            if type(b)==Jet:return NotImplemented
            b=Radical(b)
        if not b.a:return self
        if not self.a:return b
        z=self.a.copy()
        for k,t in b.a.items():
            w=z.get(k,0)+t
            if w:z[k]=w
            else:del z[k]
        return Radical(z)
    __radd__=__add__
    def __neg__(self):return Radical({k:-t for k,t in self.a.items()})
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        if type(b)!=Radical:
            if type(b)==Jet:return NotImplemented
            return Radical({k:t*b for k,t in self.a.items()}) if b else Radical(0)
        if not self.a:return self
        if not b.a:return b
        z={}
        for i,u in self.a.items():
            for j,v in b.a.items():
                k,g=root_pair(i,j); w=z.get(k,0)+u*v*g
                if w:z[k]=w
                elif k in z:del z[k]
        return Radical(z)
    __rmul__=__mul__
    def inv(self):
        if len(self.a)==1:
            (k,t),=self.a.items()
            return Radical({k:1/(k*t)})
        assert self.a
        # conjugate with respect to a prime in the support
        a=next(k for k in self.a if k!=1)
        p=-1 if a<0 else next((d for d in range(2,isqrt(a)+1) if not a%d),a)
        b=Radical({k:(-t if (k<0 if p==-1 else not k%p) else t) for k,t in self.a.items()})
        return b*(b*self).inv()
    def __truediv__(self,b):return self*(b.inv() if type(b)==Radical else 1/Q(b))
    def __rtruediv__(self,b):return self.inv()*b
    def sqrt(self):
        x=self.a.get(1,Q(0));assert set(self.a)<={1} and x>=0
        if not x:return self
        a=int(x.p*x.q);fac=1;i=2
        while i*i<=a:
            while a%(i*i)==0:fac*=i;a//=i*i
            i+=1
        return Radical({a:Q(fac,x.q)})
    def contains(self,z):assert z==0;return not self.a
    def __repr__(self):return str(self.a)
idx=[(i,n-i) for n in range(4) for i in range(n+1)]
pairs=[[(idx.index((a,b)),idx.index((i-a,j-b))) for a in range(i+1) for b in range(j+1)] for i,j in idx]
diff=[[(idx.index((i+(k==0),j+(k==1))),1+(i if k==0 else j)) for i,j in idx[:6]] for k in [0,1]]
def configure(bits,m):
    global Z,O,im,I,T
    ctx.prec=bits or 256;ctx.threads=1
    T=acb if bits else Radical;Z=T(0);O=T(1);I=acb(0,1) if bits else Radical({-1:Q(1)});im=I*m
def K(a):return Jet([a]+[Z]*9)
def var(a,k):
    v=K(a);v.b[2-k]=O;return v
def add(u,v):
    if u is None:return v
    if v is None:return u
    return [a+b for a,b in zip(u,v)]
def mul(u,v):
    if u is None or v is None:return None
    return [sum((u[i]*v[j] for i,j in js if u[i] is not Z and v[j] is not Z),Z) for js in pairs]
def scale(v,a):return [z*a for z in v] if v is not None else None
class Jet:
    __slots__=('b','t')
    def __init__(self,b,t=None):self.b=b;self.t=t
    def __add__(self,w):
        if type(w)!=Jet:w=K(O*w)
        return Jet(add(self.b,w.b),add(self.t,w.t))
    __radd__=__add__
    def __mul__(self,w):
        if type(w)!=Jet:return Jet(scale(self.b,w),scale(self.t,w))
        return Jet(mul(self.b,w.b),add(mul(self.b,w.t),mul(self.t,w.b)))
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __sub__(self,w):return self+(-w)
    def __rsub__(self,w):return -self+w
    def inv(self):
        a=O/self.b[0];b=[a]
        for js in pairs[1:]:
            b.append(-a*sum((self.b[i]*b[j] for i,j in js if i),Z))
        return Jet(b,scale(mul(b,mul(b,self.t)),-1))
    def __truediv__(self,w):return self*(w.inv() if type(w)==Jet else O/w)
    def __rtruediv__(self,w):return self.inv()*w
    def d(self,k):
        if k<3:return K(Z)
        if k==5:return Jet([Z]*10,scale(self.t,im))
        def deriv(v):return [v[j]*a for j,a in diff[k-3]]+[Z]*4 if v else None
        return Jet(deriv(self.b),deriv(self.t))
    def delta(self):return self.t[0] if self.t else Z
def transpose(A):return list(zip(*A))
def product(A,B):return [[sum(a*b for a,b in zip(u,v)) for v in transpose(B)] for u in A]
def inv(A):
    n=len(A)
    B=[list(row)+[K(O if j==i else Z) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        assert not B[i][i].b[0].contains(0)
        f=B[i][i].inv()
        B[i]=[b*f for b in B[i]]
        for j in range(n):
            if i!=j:B[j]=[a-B[j][i]*b for a,b in zip(B[j],B[i])]
    return [row[n:] for row in B]
def det(A):
    a,b,c=A
    return sum(a[i]*(b[j]*c[k]-b[k]*c[j]) for i,j,k in [(0,1,2),(1,2,0),(2,0,1)])
