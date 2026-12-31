"""Polynomial Maxwell test with coefficient extraction over Q, without collocation."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as sp
r,x=sp.symbols('r x')
delta=r*(r-2); w=1-x**2; P=r*r-8; T=4*x-2*w; S=sp.expand(P-2*T)
b=sp.Matrix([P,-2]); c=sp.Matrix([-T,1]); G=w*b*b.T+delta*c*c.T
def flux(N,t):
    return [sp.expand(z) for z in G*(S*N.diff(t)-S.diff(t)*N)]
def column(N):
    residual=[0,0]
    for t,D in [(r,delta),(x,w)]:
        for i,z in enumerate(flux(N,t)):
            residual[i]+=D*(S*z.diff(t)-3*S.diff(t)*z)
    return {(i,)+u:y for i,v in enumerate(residual) for u,y in sp.Poly(v,r,x).terms() if y}
mons=[sp.eye(2)[:,k]*r**i*x**j for k in range(2) for i in range(5) for j in range(7) if i+j<=7]
cols=[column(v) for v in mons]
rows=sorted(set().union(*cols))
mat=sp.Matrix([[a.get(u,0) for a in cols] for u in rows])
modes=[sum((c*m for c,m in zip(v,mons)),sp.zeros(2,1)) for v in mat.nullspace()]
print('PDE coefficient matrix',mat.shape,'kernel',len(modes))
assert len(modes)==7
def data(N):
    assert not column(N)
    psi,phi=N
    rods=[sp.cancel(((phi-4*u*psi)/S).subs(x,u)) for u in (1,-1)]
    H=sp.cancel(((psi+phi/2)/S).subs(r,2))
    E=sp.div(flux(N,r)[0],w*S**3,r)[0]
    E=sp.integrate(sp.cancel(E),(x,-1,1))
    Ediv=E.diff(r)
    E=E.subs(r,0)
    # polynomial part in shifted coordinate y=r-1
    U,V=[sp.Poly(sp.div(z,S,r)[0].subs(r,r+1).expand(),r) for z in N]
    C=sp.integrate(U.nth(0),(x,-1,1))/2
    proj=[sp.expand(U.nth(1)).coeff(x,1),sp.expand(V.nth(2)).coeff(x,2),
          sp.expand(U.nth(2)).coeff(x,2)*sp.Rational(2,3)]
    y=rods+[E,C]+proj+[Ediv,H]
    assert all(v.is_Rational for v in y),y
    return y
M=sp.Matrix([data(v) for v in modes]).T
print('boundary rows axes, finite outward flux, constant, psi dipole, phi x², psi quadrupole, flux slope, bolt')
print(M)
assert M[:7,:].det()!=0
def solve(inlet):
    wts=M[:7,:].inv()*sp.Matrix(inlet)
    v=sum((c*m for c,m in zip(wts,modes)),sp.zeros(2,1))
    d=data(v);assert d[:7]==inlet
    print('data',d,'numerators',*[sp.factor(i) for i in v])
    return d[-1]
# C is the asymptotic mean potential in r-1.
def response(q,d,m,l):
    y=M*M[:7,:].inv()*sp.Matrix([0,0,-q,0,d,m,l])
    assert y[-2]==-16*l
    assert y[-1]==4*d-sp.Rational(q,4)-4*m-sp.Rational(44,3)*l
    return y[-1]
args=[(1,0,0,0),(0,1,0,0),(16,1,0,0),(0,0,2,0),(0,0,0,1)]
for q,d,m,l in args:
    assert solve([0,0,-q,0,d,m,l])==response(q,d,m,l)
assert response(0,0,0,1)!=response(0,-3,0,1)
print("ell=2, with no added dipole vs adding -3 dipoles",response(0,0,0,1),response(0,-3,0,1))
print("bolt PASS")

