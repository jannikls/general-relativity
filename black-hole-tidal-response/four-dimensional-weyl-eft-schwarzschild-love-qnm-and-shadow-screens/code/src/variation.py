"""Direct variation of the Riemann representative, exact rational functions throughout."""
import verified
from flint import fmpq as Q, fmpq_mpoly_ctx
from itertools import product, permutations
from math import comb
ring=fmpq_mpoly_ctx.get(['r','t','y','a','b'])
poly=type(ring.gen(0))
one=ring.constant(1)
class F:
    __slots__=('n','d')
    def __init__(self,n=0,d=one):
        if not isinstance(n,poly):n=ring.constant(n)
        if not isinstance(d,poly):d=ring.constant(d)
        if not d:raise ZeroDivisionError()
        if not n:d=one
        elif not d.is_one():
            g=n.gcd(d)
            if not g.is_one():n,d=n//g,d//g
            lc=d.leading_coefficient()
            if lc!=1:n,d=n/lc,d/lc
        self.n,self.d=n,d
    def __bool__(a):return bool(a.n)
    def __repr__(a):return str(a.n) if a.d.is_one() else '(%s)/(%s)'%(a.n,a.d)
    def __add__(a,b):
        if isinstance(b,J):return NotImplemented
        if not a:return asF(b)
        if not b:return a
        if not isinstance(b,F):return F(a.n+b*a.d,a.d)
        if a.d==b.d:return F(a.n+b.n,a.d)
        return F(a.n*b.d+b.n*a.d,a.d*b.d)
    __radd__=__add__
    def __neg__(a):return F(-a.n,a.d)
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if isinstance(b,J):return NotImplemented
        if not a or not b:return F()
        if not isinstance(b,F):return F(a.n*b,a.d)
        return F(a.n*b.n,a.d*b.d)
    __rmul__=__mul__
    def __truediv__(a,b):
        b=asF(b)
        return F(a.n*b.d,a.d*b.n)
    def __rtruediv__(a,b):return asF(b)/a
    def __pow__(a,k):
        if k<0:return F(a.d**(-k),a.n**(-k))
        return F(a.n**k,a.d**k)
    def der(a,i):
        return F(a.n.derivative(i)*a.d-a.n*a.d.derivative(i),a.d**2)
    def dr(a,link=None):
        d=a.der(0)
        if link is not None:d+=a.der(3)*link[0]+a.der(4)*link[1]
        return d
    def at(a):return F(a.n.subs({'y':Q(1,3)}),a.d.subs({'y':Q(1,3)}))
def asF(a):return a if isinstance(a,F) else F(a)
r,tau,y,U,V=map(F,ring.gens())
link=None
extra=None
A=range(4)

class J(dict):
    def __add__(a,b):
        if not isinstance(b,J):b=const(b)
        c=J(a)
        for k,v in b.items(): c[k]=c[k]+v if k in c else v
        return J({k:v for k,v in c.items() if v})
    __radd__=__add__
    def __neg__(a):return J({k:-v for k,v in a.items()})
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,J):return J({k:v*b for k,v in a.items()})
        c=J()
        for (i,j,k),v in a.items():
            for (p,q,t),u in b.items():
                if i+p>1 or j+q>1 or k+t>4:continue
                key=i+p,j+q,k+t
                val=v*u
                c[key]=c[key]+val if key in c else val
        return J({k:v for k,v in c.items() if v})
    __rmul__=__mul__
    def __pow__(a,n):
        if n<0:
            b=1/a[0,0,0]
            y=1-a*b
            z=const(1)
            for _ in range(2):z=1+z*y
            return (z*b)**(-n)
        if n==0:return const(1)
        if n==1:return a
        z=a**(n//2)
        return z*z*a if n%2 else z*z
    def d(a,t):
        if t==3:return J()
        if t==2:return J({k:v.der(2) for k,v in a.items()})
        if t==0:return J({k:v*tau for k,v in a.items() if k[1]})
        o=J({k:v.dr(link) for k,v in a.items()})
        if extra is not None:
            for i in [0,1]:
                v=a.part(0,i)
                o+=eps*amp**i*(v.der(3)*extra[0]+v.der(4)*extra[1])
        return o
    def part(a,i=0,j=1):return a.get((i,j,0),F())
def const(a):
    if isinstance(a,J):return a
    return J({(0,0,0):asF(a)}) if a else J()
eps=J({(1,0,0):F(1)})
amp=J({(0,1,0):F(1)})
mu=const(y)
P=1-mu**2
zero=J()
pairs=list(product(A,repeat=2))
four=list(product(A,repeat=4))
def geometry(h,j=None,full=False):
    f=const(1-2/r)
    N=const(1)
    if j==0:
        f+=eps*(216/r**6-392/r**7)
        N-=eps*(108/r**6)
    if j==1:
        f+=eps*(4608/r**9-8576/r**10)
        N-=eps*(1792/r**9)
    Y=(3*mu**2-1)*Q(1,2) if ell==2 else (5*mu**3-3*mu)*Q(1,2)
    g0=[-N**2*f,f**-1,P**-1*r**2,P*r**2]
    inv=[v**-1 for v in g0]
    h=[amp*v for v in h]
    if even:
        H={(0,0):h[0]*Y,(0,1):h[1]*Y,(1,1):h[2]*Y,
           (2,2):g0[2]*h[3]*Y,(3,3):g0[3]*h[3]*Y}
    else:H={(i,3):h[i]*P*Y.d(2) for i in [0,1]}
    H.update({(b,a):v for (a,b),v in H.items()})
    g={(a,b):H.get((a,b),zero)+(g0[a] if a==b else zero) for a,b in pairs}
    gi={(a,b):-H.get((a,b),zero)*inv[a]*inv[b]+(inv[a] if a==b else zero) for a,b in pairs}
    def add(terms):return sum(terms,J())
    G={(a,b,c):add(gi[a,d]*(g[d,b].d(c)+g[d,c].d(b)-g[b,c].d(d))*Q(1,2)
                      for d in A if gi[a,d]) for a,b,c in product(A,repeat=3)}
    def riem(a,b,c,d):
        return G[a,b,d].d(c)-G[a,b,c].d(d)+add(G[a,c,u]*G[u,b,d]-G[a,d,u]*G[u,b,c] for u in A)
    Ric={(a,b):add(riem(u,a,u,b) for u in A) for a,b in pairs}
    if not full:return Ric
    def move(T,i,B):
        out={}
        for k in T:
            x=k[i]
            out[k]=add(B[x,u]*T[k[:i]+(u,)+k[i+1:]] for u in A if B[x,u])
        return out
    R=move({k:riem(*k) for k in four},0,g)
    R2=move(move(R,2,gi),3,gi)
    R3=move(R2,1,gi)
    R4=move(R3,0,gi)
    K=add(R4[k]*R[k] for k in four)
    RR={(a,b,c,d):add(R2[a,b,m,n]*R[m,n,c,d] for m,n in pairs) for a,b,c,d in four}
    T=add(RR[k]*R4[k] for k in four)
    dual={k:J() for k in four}
    for a,b,m,n in permutations(A):
        seq=(a,b,m,n)
        sign=(-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])
        for c,d in pairs:
            dual[a,b,c,d]+=R2[c,d,m,n]*(sign*r**2*Q(1,2))
    # For the dual monomial P^2 only delta P is needed. Background P vanishes.
    pon=add(dual[k]*R4[k] for k in four)
    def div(T,last):
        # divergence in first or last covariant index
        out={}
        for rest in product(A,repeat=last if last else 2):
            z=J()
            for u,v in pairs:
                if not gi[u,v]:continue
                k=rest+(u,) if last else (u,)+rest
                y=T[k].d(v)
                for i,x in enumerate(k):
                    for t in A:
                        if G[t,v,x]:y-=G[t,v,x]*T[k[:i]+(t,)+k[i+1:]]
                z+=gi[u,v]*y
            out[rest]=z
        return out
    def source(L,T):
        DD=div(div(T,3),0)
        E={}
        for a,b in pairs:
            E[a,b]=add(T[a,i,j,k]*R3[b,i,j,k] for i,j,k in product(A,repeat=3))-g[a,b]*L*Q(1,2)-2*DD[a,b]
        tr=add(gi[k]*E[k] for k in pairs)
        return {(a,b):(E[a,b]+E[b,a]-g[a,b]*tr)*Q(1,2) for a,b in pairs}
    return [source(T,{k:3*RR[k] for k in four}),source(K*K,{k:4*K*R[k] for k in four}),
            source(pon*pon,{k:4*pon*dual[k] for k in four})]

def reduced(rhs=None):
    """Prolong the Ricci system at one angle. Determine h and h' from the two free data."""
    n=2
    m=4 if even else 2
    rows=[k for k in pairs if k[0]<=k[1] and ((3 in k and k!=(3,3))!=even)]
    pinned=[1,3] if even else [0,1]
    cols=[]
    for i in range(m):
        part=[]
        for d in range(3):
            h=[F()]*m
            h[i]=r**d
            ric=geometry(h)
            part.append([ric[k].part().at() for k in rows])
        c0,c1,c2=part
        for j in range(len(rows)):
            c2[j]=(c2[j]-2*r*c1[j]+r**2*c0[j])/2
            c1[j]-=r*c0[j]
        cols.append(part)
    def diff(x,k):
        for _ in range(k):x=x.dr(link)
        return x
    M=[]
    for k in range(n+1):
        for j,key in enumerate(rows):
            M.append([sum((diff(cols[i][t][j],k-d+t)*comb(k,d-t) for t in range(3) if t<=d<=k+t),F())
                        for d in range(n+3) for i in range(m)]+[diff(rhs[key].at(),k) if rhs else F()])
    size=len(M[0])-1
    for i,z in zip(pinned,[U,V]):
        M.append([F(int(k==i)) for k in range(size)]+[F() if rhs else z])
    piv={}
    for col in range(size):
        k=next((k for k in range(len(piv),len(M)) if M[k][col]),None)
        if k is None:continue
        row=len(piv)
        M[row],M[k]=M[k],M[row]
        v=M[row][col]
        M[row]=[x/v for x in M[row]]
        piv[col]=row
        for k,w in enumerate(M):
            if k!=row and w[col]:
                M[k]=[x-w[col]*a for x,a in zip(w,M[row])]
    assert all(not any(row) for row in M[len(piv):])
    ids=list(range(m))+[m+i for i in pinned]
    assert all(i in piv and all(not x or j in piv for j,x in enumerate(M[piv[i]][:-1])) for i in ids)
    vals=[M[piv[i]][-1] for i in ids]
    return vals[:m],vals[m:]

def master(h,H,j):
    # Reconstruct the wave and evaluate its second-order equation.
    from operators import data,w
    from operators import r as rr
    v=ell*(ell+1)-2
    f=const(1-2/r); N=const(1)
    if j==0:
        f+=eps*(216/r**6-392/r**7)
        N-=eps*(108/r**6)
    if j==1:
        f+=eps*(4608/r**9-8576/r**10)
        N-=eps*(1792/r**9)
    h=[const(y)+eps*z for y,z in zip(h,H)]
    if even:
        A=const(1)
        if j==0:A+=eps*(24/(6+v*r))*(-63/r**6-2*(8*v-9)/r**5+6*v/r**4)
        if j==1:A+=eps*(384/(6+v*r))*(-82/r**9+3*(v+16)/r**8+v*(v+2)/r**7)
        psi=A*(2*r/(v+6/r))*(h[3]-f*h[1]*(1/(tau*r)))
    else:
        A=const(1)
        if j==0:A+=eps*(156/r**6)
        if j==1:A+=eps*(1152*(-157/(9*r**9)+9/r**8))
        if j==2:A+=eps*(1152*(v+2)/r**8)
        psi=A*(2*r/v)*(h[0].d(1)-tau*h[1]-h[0]*(2/r))
    _,_,_,V,dV=data(ell,even,j)
    def val(x):
        from sympy import fraction,cancel,Poly,symbols
        t=symbols('t')
        def pol(a):return sum((Q(str(z))*r**i*tau**k for (i,k),z in Poly(a,rr,t).terms()),F())
        a,b=fraction(cancel(x.subs(w**2,-t**2)))
        return pol(a)/pol(b)
    V=const(val(V))+eps*val(dV)
    res=f*N*(f*N*psi.d(1)).d(1)-(tau*tau+f*V)*psi
    assert not res.part(0,0) and not res.part(1,0),res.part(1,0)
    a=psi.part(0,0);b=psi.d(1).part(0,0)
    assert a.der(3)*b.der(4)-a.der(4)*b.der(3)

def run(l,e):
    global ell,even,link,extra
    ell=l;even=e
    link=extra=None
    h,link=reduced()
    print('GR reconstruction',l,e,h,'state derivative',link,flush=True)
    for v in geometry(h).values():assert not v.part()
    src=geometry(h,full=True)
    for j in range(3):
        extra=None
        y=geometry(h,j)
        rhs={k:-y[k].part(1)-src[j][k].part() for k in pairs}
        H,extra=reduced(rhs)
        z=geometry([const(a)+eps*b for a,b in zip(h,H)],j)
        for k in pairs:
            for i in [0,1]:
                err=z[k].part(1,i)+src[j][k].part(0,i)
                assert not err,(k,i,err)
        master(h,H,j)
        print('verified',l,'polar' if e else 'axial',['c3','c4','ct4'][j],
              'all tensor components and master residual vanish, GR rank two',flush=True)
if __name__=='__main__':
    for l in [2,3]:
        for e in [False,True]:run(l,e)

