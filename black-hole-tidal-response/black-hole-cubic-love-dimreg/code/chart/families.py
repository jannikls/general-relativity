"""Finite all-angular checks of the five symbolic reductions, without the
two-moment recoupler. Evaluate actual Gaunt projections in a spanning set."""
from flint import fmpq as Q,fmpq_poly as P,fmpq_mat as Matrix,ctx
from math import factorial
from functools import cache
import json
ctx.threads=1
X=P([0,1]);p=X**2-1
def integ(a):return sum((2*a[i]/(i+1) for i in range(0,len(a),2)),Q(0))
def L(l):return Q(l*(l+1))
@cache
def leg(l,m=0):
    a=p**l
    for _ in range(l+m):a=a.derivative()
    return a/(2**l*factorial(l))
@cache
def T(l):
    a=leg(l,2)*p
    return a/a[l]
@cache
def norm(l):
    r=integ(T(l)**2)
    assert r==Q(2**(2*l+1)*factorial(l)**2*factorial(l-2)*factorial(l+2),(2*l+1)*factorial(2*l)**2)
    return r
@cache
def radial(l,j,J):
    # Before partial integration on chi. No three-term moment identities.
    z=L(J);x,y=T(l),T(j)
    t=(L(l)+L(j))/2
    v=(72-48/(z-2))/(12-z)
    C=16*(1+p)+(160-16*v+(144-96/(z-2)-20*v)*p+(16-2*z)*p**2)/(z-2)
    chi=p*x.derivative()*y.derivative()+4*divmod(x*y,p)[0]
    rem=8*(2*v-16+(3*v-12)*p+(4+(12-z)/2)*p**2)-24*(t-z/2)/(z-2)*p**2
    return integ(C*chi+rem*x*y)
def source(l):
    return 4*((L(l)+4)*X*T(l)+p*T(l).derivative())
@cache
def crossed(l,j,J):
    t=Q(0)
    for i in range(2,min(l,j)+3):
        q=integ(source(l)*T(i))*integ(source(j)*T(i))
        if q:
            assert i!=J
            t+=q/norm(i)/(L(i)-L(J))
    return t
def solve(l,j):
    nodes=[0,2,4] if j==l else [2,4]
    basis=[];values=[]
    for m in range(l+1):
        sphere=(-p)**m
        # Both quadrupoles have m=0. Crossed pairings coincide.
        row=[integ(leg(2)**2*leg(i))*integ(leg(i)*leg(l,m)*leg(j,m)*sphere)/integ(leg(i)**2)/2 for i in nodes]
        t=sum(c*radial(l,j,i) for i,c in zip(nodes,row))
        for i in range(max(abs(l-2),abs(j-2),m),l+3):
            y=leg(i,m)
            q=integ(leg(2)*leg(l,m)*y*sphere)*integ(leg(2)*leg(j,m)*y*sphere)/integ(y*y*sphere)
            if q:t+=q*crossed(l,j,i)
        basis.append(row);values.append([t/norm(j)])
    a=Matrix(basis);b=Matrix(values)
    result=(a.transpose()*a).inv()*a.transpose()*b
    assert a*result==b
    z=L(l)
    if j==l:
        expected=[8*(15*z**3-62*z**2+24*z+360)/((4*z-15)*(4*z-3)),
                  -2*(165*z**4-818*z**3+4188*z**2-7704*z-23760)/(z*(4*z-15)*(4*z-3)),
                  -8*(5*z**4-4*z**3-5664*z**2+19224*z+34560)/(27*z*(z-2)*(4*z-3))]
    else:
        z=Q(l*(l+3));d=4*(5*z**2+14*z+368)/(3*(z+2))
        expected=[-3*z*d/(4*z-7),d]
    assert [result[i,0] for i in range(len(nodes))]==expected,(l,j,result,expected)
    return list(map(str,expected))
for l in range(2,17):
    print(json.dumps(dict(l=l,gaunt=solve(l,l)+solve(l,l+2))))
for i,j in [(2,2),(2,3),(3,3)]:
    print(json.dumps(dict(pair=[i,j],radial=[str(integ(leg(r)*T(i)*T(j))) for r in range(2,5)])))
