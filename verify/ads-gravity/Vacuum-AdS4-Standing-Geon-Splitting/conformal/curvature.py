if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from functools import lru_cache as cache
from itertools import product
from math import factorial as fac
R=fmpq_mpoly_ctx.get(('c','s','x','z','t','p'))
C,S,X,Z,T,P=R.gens()
rel=C*C+S*S-1
W=1-Z*Z
one=R.constant(1)
class L:
    # s^i w^-d t^j p^k times a polynomial
    __slots__='a','i','d','j','k'
    def __init__(self,a=0,i=0,d=0,j=0,k=0):
        self.a=a if type(a)==type(C) else R.constant(a)
        self.i,self.d,self.j,self.k=i,d,j,k
    def __bool__(self):return bool(self.a)
    def __neg__(self):return L(-self.a,self.i,self.d,self.j,self.k)
    def shift(self,i,d,j,k):
        return self.a*S**(self.i-i)*W**(d-self.d)*T**(self.j-j)*P**(self.k-k)
    def __add__(a,b):
        if not b:return a
        if not a:return b
        if type(b)!=L:b=L(b)
        l=min(a.i,b.i),max(a.d,b.d),min(a.j,b.j),min(a.k,b.k)
        return L(a.shift(*l)+b.shift(*l),*l)
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not a or not b:return zero
        if type(b)!=L:return L(a.a*b,a.i,a.d,a.j,a.k)
        return L(a.a*b.a,a.i+b.i,a.d+b.d,a.j+b.j,a.k+b.k)
    __rmul__=__mul__
    def red(self,clean=False):
        a=self.a%rel
        if not a:return zero
        i,d=self.i,self.d
        if clean:
            while d>0:
                u,v=divmod(a,W)
                if v:break
                a=u; d-=1
            if d<0:a*=W**(-d);d=0
            n=min(y[1] for y in a.monoms())
            a=a//(S**n);i+=n
        return L(a,i,d,self.j,self.k)
    def deriv(self,n):
        a,i,d,j,k=self.a,self.i,self.d,self.j,self.k
        D=a.derivative
        if n==0:return L(D(4)*T+a*j,i,d,j,k)
        if n==3:return L(D(5)*P+a*k,i,d,j,k)
        if n==2:return L(D(3)*W+2*d*Z*a,i,d+1,j,k)
        return L((D(2)+D(1)*C-D(0)*S)*S+a*i*C,i-1,d,j,k)
    def terms(self):
        u=self.red(True)
        assert not u.d,(u.d,u.a)
        return {(b,i+u.i,h,l,j+u.j,k+u.k):v for (b,i,h,l,j,k),v in u.a.terms()}
    def __repr__(u):return str(u.terms())
zero=L()
s=L(1,1);c=L(C);w=L(1,0,-1);iw=L(1,0,1)
I=range(4)
ij=list(product(I,repeat=2))
sym=[(a,b) for a,b in ij if a<=b]
def mat():return dict.fromkeys(ij,zero)
def diag(*args):
    a=mat()
    for i,b in enumerate(args):a[i,i]=b
    return a
bg=diag(L(1),L(1),s*s*iw,-s*s*w)
bi=diag(L(1),L(1),L(1,-2,-1),-L(1,-2,1))
def plus(*args):return {ab:sum((m[ab] for m in args),zero).red() for ab in ij}
def scale(h,u):return {ab:v*u for ab,v in h.items()}
def mm(a,b):return {(i,j):sum((a[i,k]*b[k,j] for k in I),zero).red() for i,j in ij}
def tr(a,b):return sum((a[i,j]*b[j,i] for i,j in ij),zero).red()
def ein(hs,N,omega=3,om2=0):
    # T = i*time, differentiate temporal harmonics at omega + om2 e^2
    g=[bg]+hs+[mat() for _ in range(N-len(hs))]
    inv=[bi]; gam=[]; contracted=[]; F=[]
    for n in range(1,N+1):
        inv.append(scale(mm(bi,plus(*(mm(g[a],inv[n-a]) for a in range(1,n+1)))),-1))
    first=[]
    for n in range(N+1):
        D={(r,a,b):((g[n][a,b].deriv(r)*omega+(g[n-2][a,b].deriv(r)*om2 if n>=2 else zero)) if r==0 else g[n][a,b].deriv(r)).red() for r in I for a,b in ij}
        first.append({(k,a,b):(D[a,b,k]+D[b,a,k]-D[k,a,b])*Q(1,2) for k in I for a,b in sym})
        G={}
        for i in I:
            for a,b in sym:
                G[i,a,b]=G[i,b,a]=sum((inv[r][i,k]*first[n-r][k,a,b] for r in range(n+1) for k in I),zero).red()
        gam.append(G)
        contracted.append([sum((G[i,i,b] for i in I),zero).red() for b in I])
    def dg(n,k,a,b,r):
        v=gam[n][k,a,b].deriv(r)
        if r:return v
        return v*omega+(gam[n-2][k,a,b].deriv(r)*om2 if n>=2 else zero)
    scal=[]
    for n in range(N+1):
        H=mat()
        scal.append(((3 if n==0 else 0)-inv[n][1,1]*(c*c+s*s*3)+
                     c*s*sum((inv[r][a,b]*gam[n-r][1,a,b] for r in range(n+1) for a,b in ij),zero)).red())
        for a,b in sym:
            ric=sum((dg(n,k,a,b,k)-dg(n,k,a,k,b) for k in I),zero)
            for r in range(n+1):
                ric+=sum((gam[r][k,a,b]*contracted[n-r][k] for k in I),zero)
                ric-=sum((gam[r][k,b,u]*gam[n-r][u,a,k] for k,u in ij),zero)
            H[a,b]=H[b,a]=(c*c*ric+2*c*(gam[n][1,a,b]*s-(c if n==0 and a==b==1 else zero))+
                           sum((g[r][a,b]*scal[n-r] for r in range(n+1)),zero)).red(True)
        F.append(H)
    return F,inv

@cache(None)
def Y(l,m):
    m=abs(m)
    y=sum((Q((-1)**i*fac(2*l-2*i),2**l*fac(i)*fac(l-i)*fac(l-2*i))*Z**(l-2*i) for i in range(l//2+1)),R.constant(0))
    assert m%2==0
    for _ in range(m):y=y.derivative(3)
    return W**(m//2)*y
def rw(l,m,f,pol,v):
    y=L(Y(l,m),j=f,k=m)
    if pol=='p':
        a,b,d,e=v
        h=diag(y*a,y*b,y*d*s*s*iw,-y*d*s*s*w)
        h[0,1]=h[1,0]=y*e
    else:
        h=mat()
        for i,a in enumerate(v):
            h[i,2]=h[2,i]=a*y*m*iw
            h[i,3]=h[3,i]=a*y.deriv(2)*w
    return h
def harmonics(u):
    r={}
    for (b,i,h,l,j,k),v in u.terms().items():
        r[j,k]=r.get((j,k),zero)+L(C**b*X**h*Z**l*v,i)
    return r
def project(F):
    # scalar coefficients and divergence / curl of mixed components
    fields=[F[0,0],F[1,1],(w*F[2,2]-iw*F[3,3])*L(Q(1,2),-2),F[0,1]]
    for i in [0,1]:
        fields.extend([(w*F[i,2]).deriv(2)-iw*F[i,3].deriv(3),F[i,3].deriv(2)-F[i,2].deriv(3)])
    out={}
    for a,h in enumerate(fields):
        for (f,m),u in harmonics(h).items():
            while u:
                l=int(u.a.degrees()[3]);y=Y(l,m)
                coef=L(sum((C**b*S**i*X**k*v for (b,i,k,d,_,_),v in u.a.terms() if d==l),R.constant(0))/y.leading_coefficient(),u.i)
                u-=coef*y
                key=l,m,f,'a' if a in (5,7) else 'p'
                out.setdefault(key,[zero]*8)[a]=coef
    return out
