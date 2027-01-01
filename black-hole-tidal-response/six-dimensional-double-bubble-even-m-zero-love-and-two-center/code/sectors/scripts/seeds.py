"""Construct each kernel from a new integer coefficient problem over Q.
Use symbolic rod gaps a,b with ends a,0,-b. No stored kernel is read."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq as Q,fmpq_mpoly_ctx,fmpq_mat
from math import prod
C=fmpq_mpoly_ctx.get(['t','s','a','b','q'])
t,s,a,b,q=C.gens()
one=C.constant(1)
D=t-s
E=[a,one*0,-b]
signs={'B':[1,0,-1],'E1':[0,1,-1],'E2':[1,-1,0],'ax':[1,-2,1],'K1':[1,1,-2],'K2':[-2,1,1],'lapse':[0,0,0]}
def op(x,e,c,h,Q2):
    P=prod(x-z for z in e)
    r=0 if x==t else 1
    log=lambda u:sum(Q(i,2)*(P/(x-z)) for i,z in zip(u,e))
    A=log(h)
    B=P.derivative(r)+2*A
    V=(1-Q2)*x+A.derivative(r)+(A**2-log(c)**2)/P
    assert V.derivative(r)==(one+Q(sum(h),2))**2-Q2
    return P,B,V
def difference(e,c,u,v,k,Q2):
    data=[op(x,e,c,d,Q2) for x,d in [(t,u),(s,v)]]
    def apply(N):
        out=0
        for i,(P,B,V) in enumerate(data):
            d=N.derivative(i);w=1-2*i
            out+=w*(P*(D**2*d.derivative(i)-2*w*k*D*d+k*(k+1)*N)+B*(D**2*d-w*k*D*N)+V*D**2*N)
        return out
    return apply
def solve(cols):
    # sparse row reduction, pivot on the fewest nonzero coefficients
    rows={}
    for i,p in enumerate(cols):
        for j,x in p.terms():rows.setdefault(j,{})[i]=x
    piv={}
    for r in sorted(rows.values(),key=len):
        while r:
            j=min(r);x=r[j]
            if j not in piv:
                piv[j]={l:y/x for l,y in r.items()};break
            for l,y in piv[j].items():
                r[l]=r.get(l,0)-x*y
                if not r[l]:del r[l]
    m=len(cols)-1
    assert len(piv)==m and m not in piv
    v=[Q(0)]*m+[Q(1)]
    for j in reversed(range(m)):v[j]=-sum(y*v[l] for l,y in piv[j].items())
    assert not sum(x*y for x,y in zip(v,cols))
    return v[:-1]
def kernel(name,c):
    h=list(map(abs,c));sigma=sum(h)//2
    d=4*sigma;k=d+1
    J=q*prod((q-i*i)**2 for i in range(1,sigma+1))
    if not sigma:J=-J
    L=difference(E,c,h,h,k,q)
    base=[]
    for i in range(d+1):
        for j in range(min(i,d-i)+1):
            X=t**i*s**j+(t**j*s**i if i!=j else 0)
            for p in range(d-i-j+1):
                for z in range(2*sigma+1):
                    base.append(X*a**p*b**(d-i-j-p)*q**z)
    v=solve([L(X) for X in base]+[-J*D**(k+2)])
    N=sum(x*y for x,y in zip(v,base))
    assert not (L(N)-J*D**(k+2)) and L(N+1)!=J*D**(k+2)
    assert N==N.compose(s,t,a,b,q)
    diag=N.compose(one,one,0*one,0*one,q)
    assert diag.is_constant() and diag
    print(name,'sigma',sigma,'unknowns',len(base),'kernel and flip OK; top diagonal',diag,'J',J)
    if sigma==2:
        x,y=[z for z,r in zip(E,h) if r==1]
        low=2*t*s-(x+y)*(t+s)+2*x*y
        assert not difference(E,c,h,h,5,one)(low)
        print('special n=1 seed OK')
    print('N =',N)
if __name__=='__main__':
    for name,c in signs.items():kernel(name,c)
