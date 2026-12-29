if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Exact Fourier coefficients of Ric(g)+3g. Coordinates (-it,x,cos(theta),i phi)."""
__author__ = "Jannik Schilling"
from functools import cache, lru_cache
from itertools import combinations_with_replacement
from math import comb
from flint import fmpq as Q, fmpq_mpoly_ctx
import sympy as sp

def check(ok, *msg):
    if not ok:
        raise ArithmeticError(*msg)

R = fmpq_mpoly_ctx.get(('c','u','z','P'))
C,U,Z,P = R.gens()
S,V = 1-C*C, 1-U*U
one = C**0
@cache
def factors(a,b,d):
    return S**a*C**b*V**d

class F:
    """s^a c^b (1-u^2)^(d/2) polynomial(c,u,x/s,pi^2)."""
    __slots__='p','a','b','d'
    def __init__(self,p=one,a=0,b=0,d=0):
        self.p,self.a,self.b,self.d=p,a,b,d
    def __bool__(self): return bool(self.p)
    def __neg__(self): return F(-self.p,self.a,self.b,self.d)
    def __mul__(self,h):
        if not isinstance(h,F): return F(self.p*h,self.a,self.b,self.d)
        if not self or not h: return O
        return F(self.p*h.p,self.a+h.a,self.b+h.b,self.d+h.d)
    __rmul__=__mul__
    def lift(self,a,b,d):
        check((self.a-a)%2==0 and (self.d-d)%2==0,'parity',self.a,a,self.d,d)
        return self.p*factors((self.a-a)//2,self.b-b,(self.d-d)//2)
    def __add__(self,h):
        if not h: return self
        if not self: return h
        if not isinstance(h,F): h=F(one*h)
        a,b,d=min(self.a,h.a),min(self.b,h.b),min(self.d,h.d)
        return F(self.lift(a,b,d)+h.lift(a,b,d),a,b,d)
    __radd__=__add__
    def __sub__(self,h): return self+(-h)
    def __rsub__(self,h): return -self+h
    def dx(self):
        p,a,b=self.p,self.a,self.b
        return F(C*(a*C*p-S*p.derivative(0)+(1-C*Z)*p.derivative(2))-b*S*p,a-1,b-1,self.d)
    def du(self):
        return F(V*self.p.derivative(1)-self.d*U*self.p,self.a,self.b,self.d-2)
    def compact(self):
        if not self: return O
        p,a,b,d=self.p,self.a,self.b,self.d
        for fac in (C,S,V):
            while True:
                q,r=divmod(p,fac)
                if r: break
                p=q
                if fac==C: b+=1
                elif fac==S: a+=2
                else: d+=2
        return F(p,a,b,d)
    def __repr__(self): return f's^{self.a}c^{self.b}v^{self.d}/2({self.p})'
O=F(one*0)
s,c,v=F(a=1),F(b=1),F(d=2)
si,ci,vi=F(a=-1),F(b=-1),F(d=-2)
I=range(4)
pairs=list(combinations_with_replacement(I,2))
def sym(f):
    a=[[O]*4 for _ in I]
    for i,j in pairs: a[i][j]=a[j][i]=f(i,j)
    return a
def put(a,i,j,x): a[i][j]=a[j][i]=x
def D(f,i,w,m):
    if not f: return O
    if i==0: return f*w
    if i==1: return f.dx()
    if i==2: return f.du()
    return f*m
g=[ci*ci,ci*ci,s*s*ci*ci*vi,-s*s*ci*ci*v]
inv=[c*c,c*c,si*si*c*c*v,-si*si*c*c*vi]
bg=sym(lambda i,j:g[i] if i==j else O)
def gamma(h,w,m):
    dh=[[[D(f,i,w,m) for f in row] for row in h] for i in I]
    return [sym(lambda i,j:inv[k]*(dh[i][j][k]+dh[j][i][k]-dh[k][i][j])*Q(1,2)) for k in I]
G=gamma(bg,0,0)
def connection(h,w,m,lower):
    # g0^{-1} Gamma(lowered) minus g0^{-1} h_partial Gamma_remainder
    raw=gamma(h,w,m)
    return [sym(lambda i,j:(raw[k][i][j]-inv[k]*sum(
        (a[k][l]*b[l][i][j] for a,b in lower for l in I if a[k][l] and b[l][i][j]),O)).compact()) for k in I]
def ric(h,w,m,B,terms):
    tr=[sum((B[k][i][k] for k in I),O) for i in I]
    def comp(i,j):
        return (3*h[i][j]+sum((D(B[k][i][j],k,w,m) for k in I),O)-D(tr[i],j,w,m)
            +sum((a[k][k][l]*b[l][i][j]-a[k][j][l]*b[l][i][k]
                  for a,b in terms for k in I for l in I),O)).compact()
    return sym(comp)
empty=sym(lambda i,j:O)
def lin(h,w,m):
    b=connection(h,w,m,[(h,G)])
    return ric(h,w,m,b,[(G,b),(b,G)]),b
def zero(e):
    for i,j in pairs:
        check(not e[i][j],i,j,e[i][j])
@cache
def harmonic(l,m):
    t=sp.Symbol('u')
    p=sp.Poly(sp.diff(sp.legendre(l,t),t,abs(m)),t)
    return F(R.from_dict({(0,i,0,0):Q(str(b)) for (i,),b in p.terms()}),d=abs(m))
def vector(y,m): return (m*vi*y,v*y.du())
def mode(name):
    pol,l,n,m=name
    return l+1+(pol=='A')+2*n,m
def freq(key):
    name,sign=key
    w,m=mode(name)
    return sign*w,sign*m
def conj(key): return (key[0],-key[1])
@cache
def seed(key):
    (pol,l,n,_),sign=key
    w,m=freq(key)
    y=harmonic(l,m)
    axial=pol=='A'
    b=Q(1)
    p=one
    for k in range(1,n+1):
        b*=Q(2*(k-1-n)*(l+n+axial+k),k*(2*k-1+2*axial))
        p+=b*C**(2*k)
    f=F(p,l+1,int(axial))
    h=sym(lambda i,j:O)
    xi=[O]*4
    if not axial:
        L=Q(l*(l+1),2)
        H=(s*c*(-w*w+L*si*si)*f+c*c*f.dx())*y
        K=(L*c*si*f+f.dx())*y
        h[0][0],h[1][1]=-H,H
        put(h,0,1,w*(s*c*f.dx()+c*c*f)*y)
        h[2][2],h[3][3]=s*s*vi*K,-s*s*v*K
        # conformal boundary K/c = w^2 - L
        a=(L-w*w)/2
        xi[1]=a*F(a=l+1,b=2)*y
        xi[0]=Q(1,3)*w*(w*w-2*L+1+a)*F(a=l,b=3)*y
        xi[2]=Q(1,3)*a*F(a=l,b=3)*v*y.du()
        xi[3]=-Q(1,3)*a*m*F(a=l,b=3)*vi*y
    else:
        for i,X in enumerate(vector(y,m),2):
            put(h,0,i,-Q(sign,w)*(f+s*c*f.dx())*X)
            put(h,1,i,sign*s*c*f*X)
            xi[i]=Q(sign,3)*F(a=l-1,b=3)*X*(v if i==2 else -vi)
    # Lie derivative
    def physical(i,j):
        A=h[i][j]*ci*ci+g[j]*D(xi[j],i,w,m)+g[i]*D(xi[i],j,w,m)
        if i==j: A+=xi[1]*g[i].dx()+xi[2]*g[i].du()
        return A.compact()
    a=sym(physical)
    zero(lin(a,w,m)[0])
    for i,j in pairs: check(not a[i][j] or a[i][j].b>=1,'boundary',key,i,j,a[i][j])
    return a

def rw(pol,l,m,h):
    y=harmonic(l,m)
    a=sym(lambda i,j:O)
    if pol=='P':
        t,r,b,k=h
        a[0][0]=t*y
        a[1][1]=r*y
        put(a,0,1,b*y)
        a[2][2],a[3][3]=k*y*vi,-k*y*v
    else:
        for i,X in enumerate(vector(y,m),2):
            for j in (0,1): put(a,j,i,h[j]*X)
    return sym(lambda i,j:a[i][j]*ci*ci)
def parts(e):
    return [e[0][0],e[1][1],e[0][1],(v*e[2][2]-vi*e[3][3])*Q(1,2),
            v*e[0][2],e[0][3],v*e[1][2],e[1][3]]
def strip(f,d):
    if not f: return O
    t=f.compact()
    check(t.d>=d,'angular pole',t,d)
    return F(t.p*V**((t.d-d)//2),t.a,t.b)
def coeff(f,k):
    return F(R.from_dict({(i,0,j,w):v for (i,u,j,w),v in f.p.terms() if u==k}),f.a,f.b)
def decompose(e,m,lmax):
    d=abs(m)
    pieces=[strip(f,d) for f in parts(e)]
    out={}
    for l in range(lmax,d-1,-1):
        y=strip(harmonic(l,m),d)
        Y=coeff(y,l-d).p.leading_coefficient()
        P=[coeff(f,l-d)* (1/Y) for f in pieces[:4]]
        A=[]
        for i in range(4): pieces[i]-=y*P[i]
        if l:
            dy=strip(v*harmonic(l,m).du(),d)
            for i in (4,6):
                b=coeff(pieces[i],l-d+1)*(-1/(l*Y))
                a=coeff(pieces[i+1],l-d+1)*(-1/(l*Y))
                pieces[i]-=b*dy+a*m*y
                pieces[i+1]-=b*m*y+a*dy
                P.append(b)
                A.append(a)
            if any(A): out['A',l]=A
        if any(P): out['P',l]=P
    check(not any(pieces),'angular remainder',pieces)
    return out

@lru_cache(1024)
def operator(pol,l,w,j):
    # Extract the coefficients of f, d_c f, d_c^2 f by testing 1,c,c^2.
    t=[]
    for k in range(3):
        h=[O]*(4 if pol=='P' else 2)
        h[j]=F(b=k)
        t.append(decompose(lin(rw(pol,l,0,h),w,0)[0],0,l).get((pol,l),[O]*(6 if l else 4)))
    return [(f.compact(),(g-c*f).compact(),((h-2*c*g+c*c*f)*Q(1,2)).compact())
              for f,g,h in zip(*t)]
def apply(op,f):
    df=-si*f.dx()
    ddf=-si*df.dx()
    return [a*f+b*df+d*ddf for a,b,d in op]
@cache
def series(k,z,n):
    # expansion of c^k (x/s)^z in s^2 at the centre
    r=[Q(1)]
    for i in range(1,n): r.append(r[-1]*Q(2*i-2-k,2*i))
    for _ in range(z):
        r=[sum(r[i-j]*Q(comb(2*j,j),(2*j+1)*4**j) for j in range(i+1)) for i in range(n)]
    return r[:n]
def sparse_solve(rows,n):
    basis={}
    for r in sorted(rows.values(),key=len):
        while r:
            k=min(r)
            if k==n: return
            a=r[k]
            if k not in basis:
                basis[k]={i:v/a for i,v in r.items() if i!=k}
                break
            del r[k]
            for i,v in basis[k].items():
                b=r.get(i,0)-a*v
                if b: r[i]=b
                elif i in r: del r[i]
    x=[Q(0)]*n+[Q(-1)]
    for k in sorted(basis,reverse=True):
        x[k]=-sum(x[i]*v for i,v in basis[k].items())
    return x[:-1]
def radial(pol,l,w,rhs,K,fourth=False):
    polar=pol=='P'
    fields=([0,1,2,3] if l>=2 else ([0,1,2] if l else ([1,2] if w and (w%2 or fourth) else [0,1]))) if polar else ([0,1] if l>=2 else [0])
    cols=[]
    for j in fields:
        op=operator(pol,l,w,j)
        # Regular and irregular solutions, including arctan(r) tails
        offset=([0,0,1,2] if polar else [1,2])[j]
        static=fourth and w==0
        extra=max(0,10-l+l%2) if static else (4 if not l else 0)
        a=-l+offset-extra
        for z,y in ([(0,0),(1,0),(2,0)]+([(3,0),(0,1),(1,1)] if static else [])):
            for k in range(0 if static else 1,K+l+extra+1 if not y else l+extra+6):
                if static and (k+z+(j==2 if polar else j==1))%2:continue
                f=F(Z**z*P**y,a,k)
                cols.append((j,f,apply(op,f),series(k,z,l+extra//2)))
    rows={}
    n=len(cols)
    for i,src in enumerate(rhs):
        fs=[r[i] for j,f,r,t in cols]+[-src]
        live=[f for f in fs if f]
        if not live: continue
        a=min(f.a for f in live)
        b=min(f.b for f in live)
        for ix,f in enumerate(fs):
            if f:
                for key,val in f.lift(a,b,0).terms():
                    rows.setdefault((i,key),{})[ix]=val
    for ix,(j,f,_,t) in enumerate(cols):
        (_,_,z,y),=list(f.p.monoms())
        if f.b==0:
            rows.setdefault(('wall',j,z%2,y+z//2),{})[ix]=Q(1,4**(z//2))
        for k,r in enumerate(t):
            if r: rows.setdefault(('centre',j,k,y),{})[ix]=r
    x=sparse_solve(rows,n)
    check(x is not None,'no solution',pol,l,w,K)
    h=[O]*(4 if polar else 2)
    for b,(j,f,_,_) in zip(x,cols):
        if b: h[j]+=b*f
    # Smooth polar spatial metric requires Hxx - K/s² = O(s^(l+2)).
    if polar:
        f=(h[1]-si*si*h[3]).compact()
        if f and f.a<l+2:
            n=(l+2-f.a)//2
            coeffs=[Q(0)]*(2*n)
            for (k,u,z,y),val in f.p.terms():
                for j,t in enumerate(series(k+f.b,z,n)):
                    coeffs[j+y*n]+=t*val
            check(not any(coeffs),'centre anisotropy',l,w,coeffs)
    return [f.compact() for f in h]
def sympy_residual(source,linear):
    # Reassemble the independent linear and quadratic numerators in SymPy.
    x=sp.symbols('c u z P')
    for i,j in pairs:
        p,q=source[i][j],linear[i][j]
        if not p or not q:
            check(not p and not q,'one-sided residual',i,j)
            continue
        base=min(p.a,q.a),min(p.b,q.b),min(p.d,q.d)
        def poly(f):
            terms={key:sp.Rational(int(v.p),int(v.q)) for key,v in f.lift(*base).terms()}
            return sp.Poly.from_dict(terms,*x,domain=sp.QQ)
        check((poly(p)+poly(q)).is_zero,'SymPy residual',i,j)

def project(a,e):
    h=seed(conj(a))
    t=sum((inv[i]*h[i][i] for i in I),O)
    val=sum((e[i][j]*inv[i]*(inv[j]*h[i][j]*(1 if i==j else 2)-
             (t*Q(1,2) if i==j else O)) for i,j in pairs),O)
    return integrate((val*s*s*ci*ci*ci*ci).compact())



def integrate(f):
    if not f:return 0*one
    check(f.a%2==0 and f.b>=0 and f.d>=0 and f.d%2==0,'poles',f.a,f.b,f.d)
    raw={}
    for (k,i,j,p),b in (f.p*V**(f.d//2)).terms():
        if i%2:continue
        k+=f.b
        check(j%2==k%2 and j<=3 and p<=1,'integral parity or degree',j,k,p)
        for t in range(k//2+1):
            n=f.a+2*t-j
            key=n,j,p
            raw[key]=raw.get(key,Q(0))+b*Q(2,i+1)*comb(k//2,t)*(-1)**t

    res=0*one
    for j in range(3,-1,-1):
        for p in range(2):
            def add(n,i,b):raw[n,i,p]=raw.get((n,i,p),Q(0))+b
            ns=[n for n,i,q in raw if (i,q)==(j,p)]
            if not ns:continue
            if j%2:
                for n in ns:
                    b=raw[n,j,p]
                    if not b:continue
                    check(n!=-1,'log',n,j,p,b)
                    res+=b*P**(p+j//2)/(2**j*(n+1))
                    add(n+1,j-1,-b*j/(n+1))
            else:
                for n in list(range(min(ns),0,2))+list(range(max(ns),0,-2)):
                    b=raw.get((n,j,p),Q(0))
                    if not b:continue
                    if n<0:
                        add(n+2,j,b*(n+2)/(n+1))
                        if j:add(n+1,j-1,-b*j/(n+1))
                    else:
                        add(n-2,j,b*(n-1)/n)
                        if j:add(n-1,j-1,b*j/n)
                res+=raw.get((0,j,p),Q(0))*P**(p+j//2)/(2**(j+1)*(j+1))
    return res

@cache
def first(a):
    h=seed(a)
    return h,lin(h,*freq(a))[1]
def total(keys):
    return tuple(map(sum,zip(*(freq(a) for a in keys))))
def residual(keys,h,lower,terms):
    w,m=total(keys)
    B=connection(h,w,m,[(h,G)]+lower)
    return ric(h,w,m,B,[(G,B),(B,G)]+terms),B
@lru_cache(500)
def second(a,b):
    # Mixed derivative, summed over the two labelled orders.
    ab=[(first(i),first(j)) for i,j in [(a,b),(b,a)]]
    lower=[(h,e) for (h,d),(k,e) in ab]
    terms=[(d,e) for (h,d),(k,e) in ab]
    w,m=total([a,b])
    source,_=residual([a,b],empty,lower,terms)
    L=a[0][1]+b[0][1]
    K=abs(freq(a)[0])+abs(freq(b)[0])+14
    fields=decompose(source,m,L)
    H=[]
    for (pol,l),rhs in fields.items():
        h=radial(pol,l,w,rhs,K)
        H.append(rw(pol,l,m,h))
    h=sym(lambda i,j:sum((k[i][j] for k in H),O).compact())
    e,B=residual([a,b],h,lower,terms)
    zero(e)
    sympy_residual(source,lin(h,w,m)[0])
    return h,B # mixed derivative, twice the symmetric coefficient

def third(keys):
    lower,terms=[],[]
    for i,a in enumerate(keys):
        h,d=first(a)
        k,e=second(*sorted(keys[:i]+keys[i+1:]))
        lower.extend([(h,e),(k,d)])
        terms.extend([(d,e),(e,d)])
    return residual(keys,empty,lower,terms)[0]
