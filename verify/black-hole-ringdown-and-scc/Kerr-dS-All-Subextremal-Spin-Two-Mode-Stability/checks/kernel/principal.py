"""Pointwise tensor certificate. All entries use the field Q(i)."""
from itertools import combinations
from sympy import I, Matrix, LeviCivita, diag, eye, linear_eq_to_matrix, symbols, sqrt

def must(test):
    if not test:
        raise ArithmeticError("failed principal Weyl implication")

def wedge(i, j):
    u,v = eye(4)[:,i],eye(4)[:,j]
    return u*v.T-v*u.T

D = range(4)
pairs = list(combinations(D,2))
g = diag(-1,1,1,1)
E, B = wedge(0,1), wedge(2,3)
U,V,W = E-I*B, wedge(0,2)+I*wedge(1,3), wedge(0,3)-I*wedge(1,2)
basis = U,V,W
for j,A in enumerate(basis):
    for k,H in enumerate(basis):
        must(sum(g[p,p]*g[q,q]*A[p,q]*H[p,q] for p,q in pairs)==-2*int(j==k))
    for p,q in pairs:
        dual = sum(LeviCivita(p,q,a,b)*g[a,a]*g[b,b]*A[a,b] for a,b in pairs)
        must(dual==-I*A[p,q])
e0,e1,e2,e3 = [eye(4)[:,i]/sqrt(2) for i in D]
for a,b,s in [(e0+e1,e2-I*e3,-1),(e0-e1,e2+I*e3,1)]:
    must(tuple((a.T*A*b)[0].expand() for A in basis)==(0,1,s*I))
    must(all((a.T*A.conjugate()*b)[0].expand()==0 for A in basis))
print("Adapted bivectors, Hodge signs and both extreme projections OK")

# 2 C^- / w = 3 U tensor U + g wedge g + i volume.
d,x,y = (symbols(name+'0:4') for name in ('d','x','y'))
DU = [x[k]*V+y[k]*W for k in D]
def divW(b,c,e):
    return sum(g[k,k]*(
        d[k]*(3*U[k,b]*U[c,e]+g[k,c]*g[b,e]-g[k,e]*g[b,c]+I*LeviCivita(k,b,c,e))
        +3*DU[k][k,b]*U[c,e]+3*U[k,b]*DU[k][c,e]) for k in D)

# Covariant derivative of w^(-1/3) U, divided by w^(-1/3).
F = [DU[k]-(d[k]/3)*U for k in D]
X = [sum(g[k,k]*F[k][k,j] for k in D)/3 for j in D]
def defect(a,b,c):
    return F[a][b,c]-(F[a][b,c]+F[b][c,a]+F[c][a,b])/3-g[a,b]*X[c]+g[a,c]*X[b]

def matrix(f):
    m,rhs = linear_eq_to_matrix([f(a,b,c) for a in D for b,c in pairs],d+x+y)
    must(rhs.is_zero_matrix)
    return m

A,C = matrix(divW),matrix(defect)
must(A.shape == C.shape == (24,12))
# Solve all eight independent equations for x and y. The following
# 24-by-24 matrix explicitly writes every CKY row as a Bianchi combination.
idx = list(A[:,4:].T.rref()[1])
must(len(idx)==8)
combination = C[:,4:]*A[idx,4:].inv()*eye(24)[idx,:]
must(combination*A==C and A.rank()==C.rank()==8)
print("Bianchi -> conformal Killing-Yano certificate over Q(i), 24 x 12, rank 8, rows", idx)
