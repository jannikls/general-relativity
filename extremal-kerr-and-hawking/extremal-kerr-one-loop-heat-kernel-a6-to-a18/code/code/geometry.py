"""Generate a rational coordinate Laplacian. Run with SymPy on a numerical host."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
import sympy as s
from itertools import product
r,y,t,p = X = s.symbols('r y t p')
D,Y,H = (r-1)**2, 1+y*y, r*r-y*y
I = range(4)
def clean(a):
    return a.applyfunc(s.cancel)
dr,dy,dt,dp = [s.eye(4).row(i) for i in I]
u,v = (dt+y*y*dp)/H, (dt+r*r*dp)/H
# Null frame, eta_01=eta_23=1/2. Orthogonal metric is H times the frame metric.
E = s.Matrix.vstack(dr+D*u, dr/D-u, Y*v+dy, v-dy/Y)
eta = s.diag(*([s.Matrix([[0,1],[1,0]])/2]*2))
g = clean(H*E.T*eta*E)
gi = clean(g.inv())
assert s.cancel(g.det()-H**2)==0
G = []
for k in I:
    lo=s.Matrix(4,4,lambda i,j:(g[i,j].diff(X[k])+g[i,k].diff(X[j])-g[k,j].diff(X[i]))/2)
    G.append(clean(gi*lo))
# contravariant constant gamma matrices in the frame
a=s.Matrix([[0,2],[0,0]])
b=s.diag(1,-1)
gam=[s.kronecker_product(c,d) for c,d in ((a,s.eye(2)),(a.T,s.eye(2)),(b,a),(b,a.T))]
for i,j in product(I,repeat=2):
    assert gam[i]*gam[j]+gam[j]*gam[i] == 2*eta.inv()[i,j]*s.eye(4)
spin=[]
for k in I:
    W=clean(eta*((E*G[k]-E.diff(X[k]))*E.inv()-s.eye(4)*H.diff(X[k])/(2*H)))
    assert clean(W.T+W)==s.zeros(4)
    spin.append(clean(sum((W[i,j]*gam[i]*gam[j]/4 for i,j in product(I,repeat=2)),s.zeros(4))))
# output g, its inverse and the first and zeroth order terms of the rough Laplacians.
def poly(a):
    z=s.Poly(a,r,y)
    assert z.domain == s.ZZ
    return ' '.join([str(len(z.terms()))]+[f'{i} {j} {v}' for (i,j),v in z.terms()])
def emit(m):
    for e in m:
        u,v=s.fraction(s.cancel(e))
        print(poly(u),poly(v))
emit(g)
emit(gi)
for C in [[s.zeros(1)]*4,G,spin]:
    size=C[0].rows
    B=s.zeros(size)
    for i in I:
        A=s.zeros(size)
        for j in I:
            d=s.cancel((H*gi[i,j]).diff(X[j])/H)
            A+=d*s.eye(size)+2*gi[i,j]*C[j]
            B+=d*C[i]+gi[i,j]*(C[i].diff(X[j])+C[j]*C[i])
        emit(clean(A))
    emit(clean(B))
