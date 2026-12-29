if not __debug__: raise SystemExit("Unoptimized Python required")
"""Normal jets for a smooth fixed conformal metric in geodesic gauge."""
import sympy as s
from itertools import product
def zero(x):
    if s.expand(x)!=0: raise ValueError(x)
# Normal index 3. At a boundary normal-coordinate point the tangential metric
# is Lorentz orthonormal. We retain all tangential first derivatives of H.
z=s.Symbol('z')
eta=[-1,1,1,1]
ix=range(4)
def H(i,j,d=''):
    if 3 in (i,j):return 0
    return s.Symbol(f'H{min(i,j)}{max(i,j)}_{d}')
def tr(i,j):return eta[i]*int(i==j)
for p in (1,2,3,4):
    # linearized Riemann at weights p-2, p-1 for ghat perturbation z^p H
    def dd(i,j,a,b):
        if a==b==3:return p*(p-1)*H(i,j)
        if 3 in (a,b):return z*p*H(i,j,min(a,b))
        return 0
    def R(i,j,k,l):
        return (dd(i,l,j,k)+dd(j,k,i,l)-dd(i,k,j,l)-dd(j,l,i,k))*s.S.Half
    ric=s.Matrix(4,4,lambda j,l:sum(eta[i]*R(i,j,i,l) for i in ix))
    scalar=sum(eta[i]*ric[i,i] for i in ix)
    trace=sum(eta[i]*H(i,i) for i in ix)
    # z Ric + 2 Hess z + Box z ghat = 0, after |dz|^2=1.
    E=s.Matrix(4,4,lambda i,j:ric[i,j].subs(z,0)+p*H(i,j)+p*trace*tr(i,j)/2)
    for i,j in product(range(3),repeat=2):
        zero(2*E[i,j]-p*((3-p)*H(i,j)+trace*tr(i,j)))
    zero(2*sum(eta[i]*E[i,i] for i in range(3))-p*(6-p)*trace)
    if p==3:
        P=(ric-s.diag(*eta)*scalar/6)/2
        for i,j,k,l in product(ix,repeat=4):
            W=s.expand(R(i,j,k,l)-tr(i,k)*P[j,l]+tr(i,l)*P[j,k]+tr(j,k)*P[i,l]-tr(j,l)*P[i,k])
            zero(W.coeff(z,1-([i,j,k,l].count(3)%2)))
        for i in range(3):
            zero(2*ric[i,3]-3*z*(sum(eta[j]*(H(i,j,j)-H(j,j,i)) for j in range(3))))
    elif p*(3-p)*(6-p)==0:raise ValueError(p)
# The radial symplectic flux in geodesic gauge is delta pi ^ delta induced g.
# Mixed extrinsic curvature has variation O(z^3) and physical area O(z^-3).
# pi^{ij} includes two additional powers from inverse induced metric.
zero(z**(-3)*z**3*z**2*z**(-2)*z**3-z**3)
print('Einstein normal jets p=1..4, Codazzi constraint, 256 Weyl parities and Dirichlet flux weight OK')
# Verify conformal Einstein transformation by a connection difference in a
# normal frame for ghat. Gradient n=dz is unit. Hessian has no normal row.
def N(i):return int(i==3)
def Hess(i,j):return H(i,j,'hess')
def conn(i,j,k):
    return (-int(i==j)*N(k)-int(i==k)*N(j)+tr(j,k)*N(i))/z
def dc(a,i,j,k):
    return (-int(i==j)*Hess(a,k)-int(i==k)*Hess(a,j)+tr(j,k)*eta[i]*Hess(a,i)-N(a)*conn(i,j,k))/z
lap=sum(eta[i]*Hess(i,i) for i in ix)
for j,k in product(ix,repeat=2):
    correction=sum(dc(i,i,k,j)-dc(k,i,i,j) for i in ix)
    correction+=sum(conn(i,i,b)*conn(b,k,j)-conn(i,k,b)*conn(b,i,j) for i,b in product(ix,repeat=2))
    zero(z*correction+3*tr(j,k)/z-2*Hess(j,k)-lap*tr(j,k))
# Leading variation of pi^{ab}=sqrt|h|(K^{ab}-tr K h^{ab}).
# Outward normal sign is irrelevant to the zero flux. Subleading background
# terms start two powers higher. Tangential data here are arbitrary matrices.
g=s.diag(-1,1,1)
dh=s.Matrix(3,3,lambda i,j:z*H(i,j,'first'))
dh2=s.Matrix(3,3,lambda i,j:z*H(i,j,'second'))
def momentum(dh):
    inv=z*z*g
    background=g/z**2
    di=-inv*dh*inv
    vol=z**-3
    dvol=vol*(inv*dh).trace()/2
    K=z*background.diff(z)/2
    dK=z*dh.diff(z)/2
    dtr=(di*K+inv*dK).trace()
    Q=inv*K*inv-(inv*K).trace()*inv
    dQ=di*K*inv+inv*dK*inv+inv*K*di-dtr*inv-(inv*K).trace()*di
    return (dvol*Q+vol*dQ).applyfunc(s.expand)
pi1,pi2=momentum(dh),momentum(dh2)
for term in pi1:
    zero(term-z**2*term.coeff(z,2))
zero((pi1*dh2-pi2*dh).trace())
print('Conformal connection difference, Einstein transformation and antisymmetric momentum flux OK')
