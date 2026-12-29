"""Off-shell Carter calculation and the infinitesimal acceleration direction."""
from functools import cache
from itertools import combinations
import sympy as sp
from sympy import I, Matrix, diff, eye, symbols
from gr4 import christoffel, riemann, _contract, norm

D = range(4)
pairs = list(combinations(D, 2))
def zero(f):
    v = norm(f)
    if v != 0:
        raise ArithmeticError(v)

def check(A):
    for f in A:
        zero(f)

def wedge(u, v):
    return u*v.T-v*u.T

r, p, tau, z, h, M, a, n, e, l, b = symbols("r p tau z h M a n e l b", real=True)
x = r,p,tau,z
Q, P = sp.Function("Q")(r), sp.Function("P")(p)
dr, dp, dt, dz = (eye(4)[:,i] for i in D)
T, Z, S = dt+p**2*dz, dt-r**2*dz, r**2+p**2
E, B = wedge(dr,T), wedge(dp,Z)
H, F = -r*E+p*B, p*E+r*B
g1 = S/Q*dr*dr.T-Q/S*T*T.T
g2 = S/P*dp*dp.T+P/S*Z*Z.T
g = g1+g2
G = g.inv().applyfunc(norm)
check(G*g-eye(4))
zero(g.det()+S**2)
C = christoffel(g,x)
for a0 in D:
    for i,j in pairs:
        nab = diff(H[i,j],x[a0])-sum(C[k,a0,i]*H[k,j]+C[k,a0,j]*H[i,k] for k in D)
        zero(nab-g[a0,i]*g[j,2]+g[a0,j]*g[i,2])
for i,j in pairs:
    dual = sum(S*sp.LeviCivita(i,j,k,m)*(G*H*G)[k,m] for k,m in pairs)
    zero(dual-F[i,j])
check(G*F*G*F*dt-dz)
print("Carter 4D metric, Hodge star, 24 principal tensor components and second generator OK", flush=True)

R = riemann(g,x)
ric = _contract(R)
phi = (r*Q.diff(r)-p*P.diff(p)-Q+P)/S**2
A = -Q.diff(r,2)/(2*S)+phi
D2 = -P.diff(p,2)/(2*S)-phi
check(ric-A*g1-D2*g2)
print("Carter R^a_bcd and all off-shell Ricci components OK", flush=True)

q0 = -h*r**4+e*r**2-2*M*r+l
p0 = -h*p**4-e*p**2+2*n*p+l

def put(v, q=q0, u=p0):
    return norm(v.xreplace({Q:q,P:u}).doit())

zero(put(A)-3*h)
zero(put(D2)-3*h)
zero(put(A,q0+b,p0)-3*h+b/S**2)
zero(put(D2,q0+b,p0)-3*h-b/S**2)

# A complex dyad-free formula.  Compare the 21 entries, including the
# imaginary part of w through the components mixing the two planes.
wr = -M*r*(r*r-3*p*p)/S**3
wi = -M*p*(3*r*r-p*p)/S**3
for idx, (i,j) in enumerate(pairs):
    for k,m in pairs[idx:]:
        W = sum(g[i,t]*R[t,j,k,m] for t in D)
        gg = g[i,k]*g[j,m]-g[i,m]*g[j,k]
        real = 3*(E[i,j]*E[k,m]-B[i,j]*B[k,m])+gg
        imag = S*sp.LeviCivita(i,j,k,m)-3*(B[i,j]*E[k,m]+E[i,j]*B[k,m])
        residual = norm(W-h*gg-wr*real+wi*imag)
        zero(put(residual,q0,p0.subs(n,0)))
zero(wr+I*wi+M/(r-I*p)**3)
print("Einstein quartics and principal Weyl formula w=-M/(r-i*p)^3 on all 21 components OK",flush=True)

# Exact first-order acceleration, allowing general NUT n here.
v = r*p
Hess = Matrix(4,4, lambda i,j: diff(v,x[i],x[j])-sum(C[k,i,j]*v.diff(x[k]) for k in D))
lap = norm((G*Hess).trace())
A1,D1 = [put(f,q0-2*b*n*r**3,p0+2*b*M*p**3).diff(b) for f in (A,D2)]
for f in A1*g1+D1*g2-2*Hess-(lap+6*h*v)*g:
    zero(put(f))
check((G*F*G).T*Matrix([v.diff(s) for s in x])+dz)
print("Accelerating Einstein tangent, including the NUT term, and J'=-d/dpsi OK",flush=True)

X = 1+h*a*a
Pa = (a*a-p*p)*(1+h*p*p)
shift = (n+b*M*a*a)/X
odd = 2*n*p+2*b*M*p**3
for j in (-1,1):
    zero(Pa.diff(p).subs(p,j*a)+2*j*a*X)
    zero((odd+shift*Pa.diff(p)).subs(p,j*a))
    slope = (odd.diff(p)+shift*Pa.diff(p,2)).subs(p,j*a)
    zero(slope.subs(n,-b*M*a*a)-4*b*M*a*a)
m = symbols('m', positive=True)  # m=M^(1/3)
J = Matrix([(1-h*a*a)/m**2,a*a/m**4]).jacobian([m,a]).det()/(3*m*m)
zero(J+4*a*X/(3*m**9))
print("Both axis displacements and signed slopes, mass-spin invariant Jacobian OK",flush=True)
