"""Twist, separation, the two axis limits and frame-independence."""
from functools import cache
from itertools import combinations, permutations
from sympy import I, LeviCivita, Matrix, diag, eye, symbols
from gr4 import norm

def zero(f):
    v = norm(f)
    if v!=0:
        raise ArithmeticError(v)

D = range(4)
g = diag(-1,1,1,1)
pairs = list(combinations(D,2))
r,p = symbols('r p')
v = symbols("v:4")
F = 0*g
for (a,b),c in zip(pairs,symbols("F:6")):
    F[a,b],F[b,a] = c,-c

# Arbitrary metric second derivatives at a first-order flat point.
coeff = symbols("G:100")
def G(a,b,c,d):
    return coeff[10*idx(a,b)+idx(c,d)]
def idx(a,b):
    i,j = min(a,b),max(a,b)
    return 4*i-i*(i-1)//2+j-i
@cache
def R(a,b,c,d):
    return (G(a,d,b,c)-G(a,c,b,d)-G(b,d,a,c)+G(b,c,a,d))/2
@cache
def ric(b,d):
    return sum(g[i,i]*R(i,b,i,d) for i in D)
def dTw(i,j):
    # derivative of epsilon_jbcd Y^b nabla^c Y^d at a point
    ans = 0
    for b,c,d in permutations([a for a in D if a!=j]):
        second = sum(R(d,c,i,k)*v[k] for k in D)
        ans += LeviCivita(j,b,c,d)*g[c,c]*g[d,d]*(g[b,b]*F[i,b]*F[c,d]+v[b]*second)
    return ans
for i,j in pairs:
    rhs = 2*sum(LeviCivita(i,j,a,b)*v[a]*g[b,b]*sum(ric(b,d)*v[d] for d in D)
                for a,b in permutations([k for k in D if k!=i and k!=j]))
    zero(dTw(i,j)-dTw(j,i)+rhs)

# Differentiate a diagonal (r,p) sector, retaining its two mixed derivatives.
A,B,Ap,Br = symbols('A B Ap Br')
gamma_rrp = Ap/(2*A)
gamma_prr = -Ap/(2*B)
gamma_ppr = Br/(2*B)
gamma_rpp = -Br/(2*A)
rrp = (2*p*A+p*p*Ap-2*gamma_rrp*p*p*A
       -2*gamma_rrp*p*p*A+2*gamma_prr*r*r*B)
ppr = (-2*r*B-r*r*Br+2*gamma_ppr*r*r*B
       +2*gamma_ppr*r*r*B-2*gamma_rpp*p*p*A)
zero(rrp-2*p*A+(p*p+r*r)*Ap)
zero(ppr+2*r*B-(p*p+r*r)*Br)

# Linear coefficient of the collapsing circle's norm at an arbitrary
# simple angular root p0.  c is the squared conformal factor at the root.
p0,Q,P1,c,d,Bphi = symbols('p0 Q P1 c d Bphi')
S = r*r+p*p
normV = (c+d*(p-p0))*Bphi**2*(P1*(p-p0)*(p0*p0+r*r)**2-Q*(p*p-p0*p0)**2)/S
slope = normV.diff(p).subs(p,p0)
zero(slope-c*Bphi**2*P1*(p0*p0+r*r))
zero(slope*P1/(4*c*(r*r+p0*p0))-Bphi**2*P1**2/4)

# Infinitesimal orthogonal change of adapted bivectors leaves the two
# extreme contractions invariant.  The simple eigenvalue can absorb
# arbitrary infinitesimal couplings to the complementary plane.
a,b,c = symbols("a b c")
J = Matrix([[0,a,b],[-a,0,c],[-b,-c,0]])
W = diag(-2,1,1)
Wp = J*W-W*J
zero(Wp[0,1]-3*a)
zero(Wp[0,2]-3*b)
for j in (-1,1):
    m = Matrix([0,1,j*I])
    zero((m.T*Wp*m)[0])
print("Twist commutator on general 4D jets, mixed Killing tensor components, circle limit and extreme invariance OK")
