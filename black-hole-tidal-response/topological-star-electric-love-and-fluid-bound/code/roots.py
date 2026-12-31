"""Frobenius evaluation with uniform inductive tails for the two 4D examples."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
from flint import arb as A, arb_poly, ctx, fmpq
import sys,platform
ctx.prec=int(sys.argv[1])
ctx.threads=1
def Q(p,q):return A(fmpq(p,q))
def evaluate(kind,par):
    N=210
    if kind=='scalar':
        C=Q(1,10)
        R=A(2)
        u=A(1)
        slope=A(2)
        y0=2
        Y=6*(1-C)/(3-6*C+2*C*C)
        def polynomial(n):
            e=2*n+2
            return arb_poly([A(e*e+e-6),-2*C*e*e+(-3*C+3*par*C*C)*e,-3*par*C*C*e])
        lead=A(4)
    else:
        C=Q(3,20)
        R=Q(1,4)
        a=(1-2*C).sqrt()
        u=1-a
        slope=(2-u)/(1-u)
        y0=3
        Y=(3-4*C)/(1-2*C)
        w=arb_poly([0,1])
        x=w*(2-w)*Q(1,2)
        def polynomial(n):
            return ((-8*x*(1-w)+5*n*(2-w)*(1-w)**2+n*n*(2-w)**2*(1-w)+n*w*(2-w))*(3*a-1+w)
                    -6*a*x*((3+2*par)*(1-w)+n*(2-w)))
        lead=4*(3*a-1)
    a0=polynomial(0)
    a1=polynomial(1)
    a2=polynomial(2)
    B=(a2-2*a1+a0)*Q(1,2)
    L=a1-a0-B
    assert a0[0].is_zero() and lead>0 and L[0]>0
    deg=max(len(z) for z in [a0,B,L])-1
    mu=sum(R**j*(B[j].abs_upper()+L[j].abs_upper()/N+a0[j].abs_upper()/N**2) for j in range(1,deg+1))
    assert mu<lead
    y=[A(1)]
    for n in range(1,N+1):
        y.append(-sum((B[j]*(n-j)**2+L[j]*(n-j)+a0[j])*y[n-j] for j in range(1,min(n,deg)+1))/(B[0]*n**2+L[0]*n))
    q=u/R
    assert q<1
    M=sum(t.abs_upper()*R**j for j,t in enumerate(y))
    err=A(0,1)*M*q**(N+1)/(1-q)
    H=sum(t*u**j for j,t in enumerate(y))+err
    dH=sum(j*t*u**j for j,t in enumerate(y))+err*(N+1+q/(1-q))
    assert H>0
    return y0+slope*dH/H-Y
print(sys.argv[2] if len(sys.argv)>2 else "local",ctx.prec)
for kind,a,b,sign in [('scalar',1410898,1410900,-1),('vortex',-369371,-369369,1)]:
    lo,hi=Q(a,10**6),Q(b,10**6)
    for j in range(42):
        mid=(lo+hi)/2
        m=sign*evaluate(kind,mid)
        if m>0:hi=mid
        else:
            assert m<0
            lo=mid
    l,r=evaluate(kind,lo),evaluate(kind,hi)
    assert sign*l<0 and sign*r>0
    print(kind,'bracket',lo.str(23),hi.str(23),'y-Y',l.str(12),r.str(12))
C=Q(177,500)
u=1-2*C
Y=2*(1-C)/u
def k(d):
    y=Y-d
    den=2*C*(6-3*y+3*C*(5*y-8))+4*C**3*(13-11*y+C*(3*y-2)+2*C*C*(1+y))+3*u**3*d*u.log()
    return Q(8,5)*C**5*u**3*d/den
new=Q(81,37120)*C**5
old=k(Q(8,2349)*(9*C/4)**29)
assert new>900*old and k(Q(81,3712)*C**5/u**3)>new
print("C=.354 old",old.str(14),"new",new.str(14),"factor", (new/old).str(10))
print('PASS')

