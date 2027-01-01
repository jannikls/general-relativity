"""Cross-check each regional integrand against direct, unsimplified real-domain differentiation."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys
from flint import arb as A,acb,arb_series as S,ctx,fmpq as Q
sys.argv=['chain',sys.argv[1],'none','256']
import chain as m
ctx.cap=3
def raw(x,y):
    B=1-y*y
    R=[((x*x-1)*B+(x*y-q)**2).sqrt() for q in m.q]
    U=(R[1]+R[2])/x
    V=R[1]*R[2]/x**2
    P=x*x-1+m.kap+sum(c*y**(2*i)*U**j*V**l/x**(2*k+2) for (k,i,j,l),c in m.C)
    return B*P,R
def direct(x,y):
    X=S([x,1]);Y=S([y,1]);B=1-y*y
    px,_=raw(X,y); py,_=raw(x,Y)
    T,R=raw(x,y)
    L=2*(x*px[1]+(x*x-1)*px[2]-y*py[1]+B*py[2])
    G=A(1)
    for (i,j),v in m.EX.items():
        factor=(((R[i]+R[j])**2-(m.q[i]-m.q[j])**2)/(4*R[i]*R[j])).sqrt()
        G*=factor**(v-2*int((i,j)==(0,3)))
    r=-L+4*G*T/B
    return T*r,r*r*B/(4*G)
count=0
for reg,(mapping,joint) in m.Rg.items():
    for u,v in [(A(2)/7,A(5)/9),(A(3)/4,A(1)/3)]:
        e,a,b,form,J=mapping(u,v)
        if e is None: e=A(1)
        x=1+(e*a)**2;y=A(1)/3+e*b
        jac=2*e*a*J*(e if joint else 1)
        for actual,ref in zip(m.f2(reg,acb(u),acb(v)),direct(x,y)):
            assert actual.real.overlaps(jac*ref) and actual.imag.contains(0)
            assert actual.real.rad()<A('1e-45')
            count+=1
print(m.kind,'unsimplified potential and direct 2-jet comparisons',count,'PASS')
