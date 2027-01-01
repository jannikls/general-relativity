"""m=1 two-rod response. Analytic finite-part moments and residual bounds."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq as Q, arb as A, arb_mat, ctx
from math import comb
from functools import lru_cache
import sys,platform
ctx.prec=int(sys.argv[1])
print("worker",ctx.prec)
def add(*args):
    out={}
    for d in args:
        for i,z in d.items(): out[i]=out.get(i,0)+z
    return {i:z for i,z in out.items() if z}
def mul(a,b):
    d={}
    for (i,j),v in a.items():
        for (k,l),w in b.items(): d[i+k,j+l]=d.get((i+k,j+l),0)+v*w
    return {i:z for i,z in d.items() if z}
def shift(d,i,j,z=1): return {(k+i,l+j):v*z for (k,l),v in d.items() if v*z}
B={(0,0):Q(1),(0,2):Q(-1)}
B2=mul(B,B)
def calc(r,N,coefs=None,rad=0):
    q=(1-r)/(1+r)
    if rad: q=A(q,rad)
    c=1-q*q
    X={(-1,0):Q(1,2),(0,1):q,(1,0):c/2,(1,2):-c/2}
    C=-Q(1,3)-c/24
    P=[X,shift(add(mul(X,X),{(0,0):C}),0,1)]
    R={(-1,0):Q(1,2),(1,0):-c/2,(1,2):c/2}
    H={(0,0):q,(1,1):-c}
    V=add(R,shift(H,0,1,2))
    def Z(i,j):
        return add(shift(V,i,j,-i*(i-1)),shift(H,i,j+1,2*i),
                   {(i+1,j):2*c*i},shift(mul(B,H),i,j-1,-2*i*j),
                   shift(R,i,j,(j+1)*(j+2)),shift(R,i,j-2,-j*(j-1)),{(i+1,j):c/2})
    src=[shift(X,1,0,c/2),shift(add({(0,1):q,(1,2):q*q,(1,0):C},
             shift(B,1,0,3*c/4),shift(B,2,1,q*c),shift(B2,3,0,c*c/4)),0,1,c/2)]
    if not rad: assert src==[add(*(shift(Z(i,j),0,0,v) for (i,j),v in Pj.items())) for Pj in P]
    @lru_cache(None)
    def mon(k,j):
        # y=sgn*(u-1), u in [1+sgn*q,2]; W=1/((1-sgn*q)*u).
        val=A(0)
        for s in (-1,1):
            a=A(1+s*q); b=A(1-s*q)
            tmp=A(0)
            for i in range(j+1):
                n=i+1-k
                if k==0:
                    t=((2**n)*(1/A(n)-b.log())-a**n*(1/A(n)+(2/(b*a)).log()))/n
                else:
                    t=((A(2)**n-a**n)/n if n else (2/a).log())/(k*b**k)
                tmp+=t*(s**j*(-1)**(j-i)*comb(j,i))
            val+=tmp
        # subtract the constant term at w=1/(X-qy+R) as X -> infinity
        def inty(h): return Q(2,h+1) if h%2==0 else Q(0)
        if k==-1: val-=2*q*inty(j+1)
        if k==-2: val+=2*q*q*inty(j+2)-c*(inty(j)-inty(j+2))
        assert k>=-2
        return val
    def integ(d): return sum((A(v)*mon(i,j) for (i,j),v in d.items()),A(0))
    def dot(d,e):
        return sum((A(v)*sum((A(u)*mon(i+k,j+l) for (k,l),u in e.items()),A(0)) for (i,j),v in d.items()),A(0))
    base=[(i,j) for i in range(1,N+1) for j in range(N+1)]
    M=len(base)
    if coefs is None:
        # least squares for the residual norm. Only midpoints used for trial.
        v=[Z(i,j) for i,j in base]
        e=[shift(mul(B2,z),1,0,2) for z in v]
        gram=arb_mat(M,M)
        for i in range(M):
            for j in range(i+1): gram[i,j]=gram[j,i]=dot(v[i],e[j])
        rhs=arb_mat([[dot(z,S) for S in src] for z in e])
        ans=gram.solve(rhs).mid()
        coefs=[{key:ans[i,j] for i,key in enumerate(base)} for j in (0,1)]
    v=coefs
    res=[add(S,*(shift(Z(*key),0,0,-z) for key,z in v[j].items())) for j,S in enumerate(src)]
    gap=[integ(shift(mul(B2,mul(u,u)),1,0,2)) for u in res]
    def flux(i,j):
        return integ(mul(B,add(mul(add(v[i],shift(P[i],0,0,-1)),src[j]),mul(v[j],res[i]))))
    k=flux(1,1)*3/4
    a=flux(0,1); b=flux(1,0)
    assert a.overlaps(b)
    err=(abs(gap[0])*abs(gap[1])).abs_upper().sqrt()
    cross=(a+A(0,err))*A(5).sqrt()/4
    interval=k.union(k+gap[1]*3/4)
    print('ratio',r,'deg',N,'K22',interval.str(16),'K21',cross.str(16),'gaps',*[z.str(5) for z in gap],flush=True)
    return interval,cross,coefs
if __name__=='__main__':
    for s in sys.argv[3:]:
        calc(Q(s),int(sys.argv[2]))
