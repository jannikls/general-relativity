"""Exact minor proof on the product throat, with a connection-variation construction.
Run using SymPy's Python integer backend.
"""
from itertools import product,combinations_with_replacement
from functools import lru_cache
import sympy as S
c,v,b=S.symbols('c v b')
I=range(4)
g=S.Matrix(4,4,lambda i,j:int(i^1==j))
F=S.zeros(4);F[0,1]=1;F[1,0]=-1
Ric=S.diag(-1,-1,1,1)*g
def R(a,d,i,j):
    if a//2==d//2==i//2==j//2:
        return (2*(a//2)-1)*(g[a,i]*g[d,j]-g[a,j]*g[d,i])
    return 0
def grad(a,*k):
    n=k.count(0)-k.count(1);j=k.count(2)-k.count(3)
    return (S.S.One,(c-n*(n-1))/2,S.S.One,(j*(j-1)-v)/2)[a]
K=list(combinations_with_replacement(I,2))+[(i,) for i in I]
y=S.symbols('y:14')
h=S.Matrix(4,4,lambda i,j:y[K.index(tuple(sorted((i,j))))])
A=S.Matrix(y[10:])
@lru_cache(None)
def dg(a,i,j):
    return (grad(i,a,j)*h[a,j]+grad(j,a,i)*h[a,i]-grad(a,i,j)*h[i,j])/2
@lru_cache(None)
def dr(a,d,i,j):
    return S.expand(grad(i,a,j,d)*dg(a,j,d)-grad(j,a,i,d)*dg(a,i,d))
dRic=S.Matrix(4,4,lambda d,j:sum(dr(a,d,a^1,j) for a in I))
ds=S.expand((g*dRic-g*h*g*Ric).trace())
def wedge(H,J,a,d,i,j):
    return H[a,i]*J[d,j]-H[a,j]*J[d,i]-H[d,i]*J[a,j]+H[d,j]*J[a,i]
@lru_cache(None)
def dc(a,d,i,j):
    curved=dr(a,d,i,j)+sum(h[a,k^1]*R(k,d,i,j) for k in I)
    return S.expand(curved-(wedge(g,dRic,a,d,i,j)+wedge(h,Ric,a,d,i,j))/2+ds*wedge(g,g,a,d,i,j)/12)
B=S.Matrix(4,4,lambda a,i:sum(dc(a,d,i,j)*(grad(j^1,a,d,i,j)*grad(d^1,j^1,a,d,i,j)+Ric[d^1,j^1]/2) for d,j in product(I,repeat=2)))
f=S.Matrix(4,4,lambda i,j:grad(i,j)*A[j]-grad(j,i)*A[i])
X=f-h*g*F-F*g*h+(h*g).trace()*F/2
M=S.Matrix([sum(grad(i^1,i,j)*X[i,j] for i in I) for j in I])
SS=F*g*F.T
assert Ric==2*SS-g*(g*SS).trace()/2
dSS=f*g*F.T+F*g*f.T-F*g*h*g*F.T
E=dRic-g*ds/2-2*dSS+h*(g*SS).trace()/2+g*(g*dSS-g*h*g*SS).trace()/2
def mat(rows):return S.Matrix(rows).jacobian(y).applyfunc(S.expand)
grav=mat([E[k]-4*b*B[k] for k in K[:10]])
op=grav.col_join(mat(M))
# Independent infinitesimal gauge images, including the compensating U(1).
z=S.symbols('z:5')
G=S.Matrix([grad(i,j)*z[j]+grad(j,i)*z[i] for i,j in K[:10]]+
           [sum(z[i^1]*F[i,j] for i in I)+grad(j)*z[4] for j in I]).jacobian(z)
for l in (0,1,2):
    ix=[i for i,k in enumerate(K) if abs(k.count(2)-k.count(3))<=l]
    cols=[0,1,4] if l==0 else list(range(5))
    a=op.extract(ix,ix);gauge=G.extract(ix,cols)
    if l<2:
        a=a.subs(v,l*(l+1));gauge=gauge.subs(v,l*(l+1))
    assert (a*gauge).applyfunc(S.expand)==S.zeros(len(ix),len(cols))
    pick={c:-1,v:6,b:1}
    def piv(m):return list(m.subs(pick).rref()[1])
    cg=piv(gauge.T)
    comp=[i for i in range(len(ix)) if i not in cg]
    rows=piv(a[:,comp].T)
    print(l,'indices',ix,'gauge rows',cg,'minor',rows,comp,flush=True)
    dg0=S.factor(gauge[cg,:].det())
    dm=S.factor(a[rows,comp].det(method='domain-ge'))
    print(l,'gauge',dg0,'equations',dm,flush=True)
    mass=1+2*b*(v-c)
    em=c**2-2*c*v-2*c+v**2-2*v
    expected=[mass.subs(v,0),(c-6)**2*mass.subs(v,2)**3/2,-mass**5*em**2/8][l]
    assert dg0==2 and S.expand(dm-expected)==0
print("RN exact symbolic checks passed")
