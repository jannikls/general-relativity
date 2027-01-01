"""Odd scalar: project weakly in the energy form. Compute flux by integration of Laurent polynomials."""
from functools import cache
import sympy as sp
from flint import arb as A,arb_mat,ctx,fmpq as Q
ctx.prec=320
ctx.threads=1
if not __debug__:raise SystemExit(2)
w,y,q=sp.symbols('w y q')
B=1-y*y
c=1-q*q
R=(1-c*B*w*w)/(2*w)
X=R+q*y+c*B*w
H=q-c*y*w
T=[X,y*(X**2-sp.Rational(1,3)-c/24)]
# from the flat operator conjugated by sqrt(B)
src=[c*w*X/2,c*y*(w*(X**2-sp.Rational(1,3)-c/24)/2-R/4)]
def op(f):
    dy=sp.diff(f,y); dw=sp.diff(f,w)
    return (2*R+c*w/2)*f+R*(4*y*dy-B*dy.diff(y))+2*w*((c*w+y*H)*dw-B*H*dy.diff(w))-w*w*(R+2*y*H)*dw.diff(w)
for t,r in zip(T,src):assert not sp.cancel(op(t)-r)
@cache
def terms(f):
    return [(i-2,j,k,Q(str(a))) for (i,j,k),a in sp.Poly((w*w*f).expand(),w,y,q).terms()]
def run(r,N,coeff=None):
    a=(1-r)/(1+r)
    @cache
    def segment(sign,k,j):
        # integral (u-1)^j/u^k on [1+sign*a,2]
        if j:return segment(sign,k-1,j-1)-segment(sign,k,j-1)
        low=1+sign*a
        return (A(2)**(1-k)-low**(1-k))/(1-k) if k!=1 else (2/low).log()
    @cache
    def basic(k,j):
        val=A(0)
        for e in [1,-1]:
            if k:term=segment(e,k,j)/(k*(1-e*a)**k)
            else:
                # log(2/((1-e*a)*u)), integrate by parts
                term=(-(1-e*a).log()-(e*a)**(j+1)*(2/(1-a*a)).log()+segment(e,1,j+1))/(j+1)
            val+=e**j*term
        def even(n):return Q(2,n+1) if n%2==0 else Q(0)
        if k==-1:val-=2*a*even(j+1)
        if k==-2:val+=2*a*a*even(j+2)-(1-a*a)*(even(j)-even(j+2))
        assert k>=-2
        return val
    @cache
    def weighted(k,j,d):
        return basic(k,j)-basic(k,j+2) if d==1 else 2*(basic(k+1,j)-2*basic(k+1,j+2)+basic(k+1,j+4))
    def poly(f):
        ans={}
        for i,j,k,b in terms(f):ans[i,j]=ans.get((i,j),A(0))+a**k*b
        return ans
    def dot(U,V,d=1):
        return sum((x*z*weighted(i+k,j+l,d) for (i,j),x in U.items() for (k,l),z in V.items()),A(0))
    def sub(v,sc,u):
        for key,z in u.items():v[key]=v.get(key,A(0))-sc*z
    idx=[(i,j) for i in range(1,N+1) for j in range(N+1)]
    L=[poly(op(w**i*y**j)) for i,j in idx]
    F=list(map(poly,src))
    if coeff is None:
        base=[{key:A(1)} for key in idx]
        G=arb_mat([[dot(u,v) for v in L] for u in base])
        h=arb_mat([[dot(u,v) for v in F] for u in base])
        coeff=G.solve(h).mid()
    V=[{key:coeff[i,j] for i,key in enumerate(idx)} for j in (0,1)]
    errors=[dict(u) for u in F]
    for j in (0,1):
        for i,b in enumerate(L):sub(errors[j],coeff[i,j],b)
    gaps=[dot(e,e,2) for e in errors]
    def flux(i,j):
        v=dict(V[i])
        sub(v,1,poly(T[i]))
        return dot(v,F[j])+dot(V[j],errors[i])
    diag=flux(1,1)*3/4
    off=flux(0,1)
    assert off.overlaps(flux(1,0))
    cross=(off+A(0,(gaps[0]*gaps[1]).abs_upper().sqrt()))*A(5).sqrt()/4
    interval=diag.union(diag+3*gaps[1]/4)
    print(r,N,'K22',interval.str(15),'K21',cross.str(15))
    return interval,cross,coeff
l=A(Q(5489709681,10**10));h=A(Q(5489709685,10**10))
assert run(l,10)[0]>0
assert run(h,10)[0]<0
coeff=run((l+h)/2,3)[2]
v=run(l.union(h),3,coeff)[1]
assert v>Q(5,1000) and v<Q(6,1000)
