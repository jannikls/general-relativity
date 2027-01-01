"""Independent coefficient tests for the two far tails and the conducting wall."""
from modes import *
from math import comb,factorial as fac
from fractions import Fraction as Q
import sympy as S
ctx.prec=int(sys.argv[1])
def far(l,b):
    # Polynomial multiplying exp(t)t^(-l), with t=i*w*|x|
    c=[Q((-2)**j*comb(b,j)*fac(2*l-j),fac(2*l)) for j in range(b+1)]+[Q(0)]
    for j in range(b+1):
        assert (j+1)*(j-2*l)*c[j+1]+2*(j-b)*c[j]==0
    return sum(c[j]/fac(2*l+1-j) for j in range(b+1))
def wall(s):
    # Compile a pair of rational coefficients in the basis R,R' along the ODE.
    r,a,k,E=S.symbols('r a k E'); q=r**2+a**2; D=q-2*r; x=r-1
    def generator(s):
        return S.Matrix([[0,1],[(k**2*q**2-2*s*x*k*q)/D**2+
              (4*s*k*r+E-a*a*k**2-s*(s+1))/D,-2*(s+1)*x/D]])
    A=generator(s)
    def deriv(P):
        return (P.diff(r)+P*A).applyfunc(S.cancel)
    P=S.Matrix([[D**s,0]])
    for _ in range(2*s):
        P=(deriv(P)-k*q/D*P).applyfunc(S.cancel)
    P=(D**s*P).applyfunc(S.cancel)
    J=P.col_join(deriv(P))
    assert (deriv(J)-generator(-s)*J).applyfunc(S.cancel)==S.zeros(2)
    B=S.Poly(P[1],k,E)
    if s==1:
        assert S.expand(P[1]+2*k*q*D)==0
    else:
        assert B.total_degree()==3
        assert S.Poly(S.cancel(P[1]+4*q*D*(2*q*q-a*a*D)*k**3),k,E).total_degree()<=2
    return str(S.factor(P[1]))
n=0
for l in range(1,41):
    for s in range(min(l,2)+1):
        assert far(l,l+s)+far(l,l-s)==Q((-1)**(l+s)*2**(2*l+1)*fac(l+s)*fac(l-s),fac(2*l)*fac(2*l+1))
        n+=1
out=dict(tail_pairs=n,wall1=wall(1),wall2=wall(2))
print(out)
emit('identities'+sys.argv[1],[out])
