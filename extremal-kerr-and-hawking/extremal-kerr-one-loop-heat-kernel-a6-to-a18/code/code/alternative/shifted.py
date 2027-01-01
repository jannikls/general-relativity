if not __debug__: raise SystemExit("Disable optimized Python before verification")
"""Generate polynomial PDE in a doubly shifted Carter chart by Cartan's method."""
from sympy import Matrix, eye, zeros, symbols, expand, cancel, Poly, kronecker_product, diag
from itertools import product
r,y,t,p=symbols('r y t p')
X=r,y,t,p
I=range(4)
H=r*r-y*y
dr,dy,dt,dp=[eye(4)[i,:] for i in I]
U,V=dt+y*y*dp,dt+r*r*dp
co=Matrix.vstack(U,dr-(r-1)**2*U/(2*H),V,-dy+(1+y*y)*V/(2*H))
def simp(A): return A.applyfunc(cancel)
dual=simp(co.inv())
eta=eye(4)[[1,0,3,2],:]
metric=simp(co.T*eta*co)
G=simp(H*dual*eta*dual.T)
if simp(metric*G)!=H*eye(4) or cancel(metric.det()-H**2)!=0: raise ArithmeticError()
# C_{ijk} = <[e_i,e_j],e_k> from exterior derivatives of the coframe
C=[simp(dual.T*Matrix(4,4,lambda i,j: co[k^1,i].diff(X[j])-co[k^1,j].diff(X[i]))*dual) for k in I]
# Koszul: lower connection <e_k,nabla_i e_j>
K=[Matrix(4,4,lambda k,j: cancel((C[k][i,j]-C[i][j,k]+C[j][k,i])/2)) for i in I]
omega=[simp(sum((K[a]*co[a,i] for a in I),zeros(4))) for i in I]
for w in omega:
 if simp(w+w.T)!=zeros(4): raise ArithmeticError()
# Real Clifford module on exterior forms of a two-plane
g=[]
for k in (0,1):
 a=zeros(4)
 for b in I:
  if b&(1<<k)==0: a[b+(1<<k),b]=(-1)**(b% (1<<k))
 g.extend([a,2*a.T])
for i,j in product(I,repeat=2):
 if g[i]*g[j]+g[j]*g[i]!=2*eta[i,j]*eye(4):raise ArithmeticError()
sp=[simp(sum((w[k,j]*g[k]*g[j] for k,j in product(I,repeat=2)),zeros(4))/4) for w in omega]
# Multiply each entire PDE by 16 H^m, clearing B,C together.
def emit(expr):
 poly=Poly(cancel(expr),r,y,domain='ZZ')
 terms=[(a,b,c) for (a,b),c in poly.terms() if c]
 print(len(terms),*(i for row in terms for i in row))
for v in metric:emit(v*2*H)
emit(2*H)
emit(H)
for v in G: emit(v)
for A in [[zeros(1)]*4,[eta*w for w in omega],sp]:
 rank=A[0].rows
 J=[simp(sum((G[i,j]*A[j] for j in I),zeros(rank))) for i in I]
 V=simp(sum((J[i].diff(X[i])+A[i]*J[i] for i in I),zeros(rank)))
 B=[simp(2*J[i]+eye(rank)*sum(G[i,j].diff(X[j]) for j in I)) for i in I]
 terms=[a for m in B+[V] for a in m]
 for h in range(6):
  if all(cancel(a*16*H**h).is_polynomial(r,y) for a in terms):break
 fac=16*H**h
 emit(fac)
 for a in terms:emit(a*fac)
