"""Conformal covariance, Killing transport and eigenvalue calculations."""
from itertools import combinations, product
from sympy import Matrix, diag, eye, expand, symbols, Rational

def zero(f):
    v = expand(f)
    if v!=0:
        raise ArithmeticError(v)

def check(A):
    for f in A:
        zero(f)

def wedge(u,v):
    return u*v.T-v*u.T

D = range(4)
g = diag(-1,1,1,1)
e0,e1,e2,e3 = [eye(4)[:,i] for i in D]
E, B = wedge(e0,e1), wedge(e2,e3)
r,p = symbols('r p')
H = -r*E+p*B
F = p*E+r*B
xi = Matrix(symbols("v:4"))
eta = g*xi
# Extract dr and dp from the two components of the closed CKY equation.
dr = Matrix([-(g[a,0]*eta[1]-g[a,1]*eta[0]) for a in D])
dp = Matrix([g[a,2]*eta[3]-g[a,3]*eta[2] for a in D])
zero(dr.dot(g*dp))
zero(dr.dot(xi))
zero(dp.dot(xi))
zero(dr.dot(g*dr)-xi[0]**2+xi[1]**2)
zero(dp.dot(g*dp)-xi[2]**2-xi[3]**2)
K = g*F*g*F
check(K-diag(p*p,p*p,-r*r,-r*r))
# A formal Killing jet preserving H commutes with K automatically.
pairs = list(combinations(D,2))
Y = sum((v*wedge(eye(4)[:,a],eye(4)[:,b]) for v,(a,b) in zip(symbols("c:6"),pairs)),0*g)
# K = H^2 + (p^2 - r^2) Id on raising the first indices.
check(K-g*H*g*H-(p*p-r*r)*eye(4))
W = g*Y
J = W*g*H-g*H*W
check(W*K-K*W-J*g*H-g*H*J)
print("Closed CKY eigenvalue gradients, orthogonality and Killing tensor commutator OK")

# Variation of the conformal connection. f denotes d(log Omega).
f = Matrix(symbols("f:4"))
def dC(k,a,b):
    return int(k==a)*f[b]+int(k==b)*f[a]-g[a,b]*g[k,k]*f[k]
extra = (f.T*g*Y).T
for a in D:
    for b,c in pairs:
        nab = 3*f[a]*Y[b,c]-sum(dC(k,a,b)*Y[k,c]+dC(k,a,c)*Y[b,k] for k in D)
        exterior = f[a]*Y[b,c]+f[b]*Y[c,a]+f[c]*Y[a,b]
        zero(nab-exterior-g[a,b]*extra[c]+g[a,c]*extra[b])
print("Conformal exponent three and induced current for an arbitrary two-form OK")

# Inhomogeneous Killing transport. A_abc=nabla_a nabla_b V_c.
# k_bc=nabla_b V_c+nabla_c V_b, C_abc=A_abc-A_bac.
U = symbols("A:64")
def d2(a,b,c):
    return U[16*a+4*b+c]
def dk(a,b,c):
    return d2(a,b,c)+d2(a,c,b)
def comm(a,b,c):
    return d2(a,b,c)-d2(b,a,c)
for a,b,c in product(D,repeat=3):
    zero(2*d2(a,b,c)-dk(a,b,c)-dk(b,c,a)+dk(c,a,b)
        -comm(a,b,c)+comm(a,c,b)+comm(b,c,a))
print("Killing transport identity for all 64 second derivatives OK")
