from engine import *
import ctypes as ct
lib=ct.CDLL(str(Path(__file__).with_name('model.dylib')))
ptr,integer,string=ct.c_void_p,ct.c_int,ct.c_char_p
for name,out,args in [('version',string,[]),('setup',None,[integer]),('make',ptr,[string,string,integer]),('release',None,[ptr]),('plusm',ptr,[ptr,ptr,integer]),('times',ptr,[ptr,ptr,integer]),('inflate',None,[ptr,string]),('value',string,[ptr,integer,integer])]:
    fn=getattr(lib,name)
    fn.restype=out
    fn.argtypes=args
assert lib.version()==b'3.6.0'
D=4
lib.setup(D)
def st(x):
    assert x.is_finite()
    return x.str(38,more=True).encode()
def const(x,i=0):
    if isinstance(x,T):return x
    x=C(x)
    return T(lib.make(st(x.real),st(x.imag),i))
class T:
    __slots__=('p',)
    def __init__(self,p):self.p=p
    def __del__(self):lib.release(self.p)
    def __add__(self,y):
        y=const(y)
        return T(lib.plusm(self.p,y.p,0))
    __radd__=__add__
    def __sub__(self,y):
        y=const(y)
        return T(lib.plusm(self.p,y.p,1))
    def __rsub__(self,y):return const(y)-self
    def __neg__(self):return self*(-1)
    def __mul__(self,y):
        sc=int(not isinstance(y,T))
        y=const(y)
        return T(lib.times(self.p,y.p,sc))
    __rmul__=__mul__
    def __truediv__(self,y):return self*(y.inv() if isinstance(y,T) else 1/C(y))
    def __rtruediv__(self,y):return self.inv()*y
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if not n:return const(1)
        if n==1:return self
        t=self**(n//2)
        return t*t*self if n%2 else t*t
    def err(self,r):
        lib.inflate(self.p,st(r))
        return self
    def get(self,i=0):
        return C(*(R(lib.value(self.p,i,j).decode()) for j in (0,1)))
    def norm(self,i=0):
        return R(lib.value(self.p,-i-1,0).decode())
    def ball(self):return self.get()+box(self.norm(1))
    def inv(self):
        c=self.get().mid()
        y=(c-self)*(1/c)
        q=y.norm()
        assert q<1,(c,q)
        v=const(1)
        for i in range(D):v=1+y*v
        return v.err(q**(D+1)/(1-q))*(1/c)
    def analytic(self,method,r):
        c=self.get().mid()
        y=self-c
        assert r>0
        if method in ("sqrt","log"):
            assert c.real>r or abs(c.imag)>r, (method,c,r)
        q=y.norm()/r
        assert q<1
        ctx.cap=D+1
        s=getattr(flint.acb_series([c,1]),method)()
        v=const(s[D])
        for i in reversed(range(D)):v=v*y+s[i]
        g=getattr(c+box(r),method)()
        if method=='gamma':
            z=c+box(r)
            m=R(1)
            while not z.real>1:
                assert lo(z)>0
                m/=lo(z)
                z+=1
            g=m*z.real.gamma()
        if method=='rgamma' and not g.is_finite():
            z=c+box(r)
            m=R(1)
            while not z.real<0:
                z-=1
                assert lo(z)>0
                m/=lo(z)
            g=m*(1-z.real).gamma()*(R.pi()*abs(z.imag)).exp()/R.pi()
        return v.err(up(g)*q**(D+1)/(1-q))
    def sqrt(self):return self.analytic('sqrt',R(1)/2)
    def exp(self):return self.analytic('exp',R(2))
    def log(self):return self.analytic('log',lo(self.get())/3)
    def gamma(self):return self.analytic('gamma',R(1)/10)
    def rgamma(self):return self.analytic('rgamma',R(1)/4)

from math import comb
from functools import lru_cache

@lru_cache(None)
def basis(L):
    # Cleared shifts on y^i
    def coeff(i,j,k):
        return sum(comb(i,r)*comb(j,k-r)*2**(k-r) for r in range(max(0,k-j),min(i,k)+1))
    return [[[coeff(L,L,k)-coeff(L-i,L,k),-coeff(L-i,L,k),coeff(L,L-i,k)-coeff(L-i,L,k)] for k in range(2*L+1)] for i in range(L+1)]

def tside(par,z,s,N,L):
    t,d,p,u=par
    h=t-R(5)/2+z
    B=ode.diagonal(h,t,d,u)
    g=2*s*z
    # den=ref*l*(l+g*y), A=Bpoly-den-F
    den=[const(1),2+2*g,1+3*g+g*g,g*(1+g)]
    j=h+int(s==1)
    F=[const(0),*ode.coupling(t,d,p,j,s)]
    A=[const(0),const(0),B-s*d*t*(2+g)-F[2],B*(2+g)-s*d*t*(1+g)-F[3],B*(1+g)-F[4]]
    r=R(1)/N
    def norm(a,start=0):return sum(c.norm()*r**(i-start) for i,c in enumerate(a) if i>=start)
    low=(1-g.norm()*r)**2
    assert g.norm()*r<1
    gain=1-(norm(F)+norm(A,2)*r/(L+1))/low
    assert gain>0
    base=basis(L)
    # coefficients in (den,A,F), propagated residual
    res=[const(0) for i in range(L+2)]
    poly=[]
    err=R(0)
    for i in range(L+1):
        v=-res[i+1]/i if i else const(1)
        poly.append(v)
        for column,arr in enumerate((den,A,F)):
            for j,c in enumerate(arr):
                if (column==1 and j<2) or (column==2 and j==0):continue
                q=c*v
                for l in range(max(0,2-j),L+2-i-j):
                    a=base[i][l][column]
                    if a:res[i+j+l]=res[i+j+l]+q*a
                # tail triangle bound
                err+=q.norm()*high(L,N,i,j,column)
    e=err/low/gain*r**(L+1)*(r+R(1)/(L+1))
    def val(n):
        v=poly[-1]
        for x in reversed(poly[:-1]):v=v/n+x
        return v.err(e)
    v,w=val(N),val(N+1)
    for n in range(N-1,0,-1):
        Fk=F[4]+n*(F[3]+n*(F[2]+n*F[1]))
        v,w=(1+(B-s*d*t*n)/(n*(n+g)))*v-Fk*w/(n*(n+g)*(n+1)*(n+1+g)),v
    return v,F[4]*w/(1+g)
@lru_cache(None)
def high(L,N,i,j,c):
    return sum((R(abs(row[c]))*R(N)**(L+2-i-j-l) for l,row in enumerate(basis(L)[i]) if i+j+l>=L+2),R(0))

def det(par,z,N=64,L=9):
    t,d,p,u=par
    h=t-R(5)/2+z
    a,b=tside(par,z,1,N,L)
    c,e=tside(par,z,-1,N,L)
    f,_=tside(par,-z,1,N,L)
    k,_=tside(par,-z,-1,N,L)
    return ((ode.diagonal(h,t,d,u))*a-b)*c-e*a,a*k,c*f,(a,c,f,k)
def angular(m,c,A,N=48):
    V,Z=ode.angular_parameters(m,c,A)
    assert 2*c.norm()<3 and Z.norm()+V.norm()/N+12*(1+(m+3)*R(1)/N)<R(N)/2
    # propagate tail as independent analytic error
    r=const(0).err(R(6)/(N+1))
    for k in range(N,0,-1):
        upper,diag,lower=ode.angular_row(k,m,c,V,Z)
        r=-lower/(diag+upper*r)
    return V+ode.angular_row(0,m,c,V,Z)[0]*r
