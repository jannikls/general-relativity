"""Local curvature jet tests at the prescribed split, independent of the global interval cover.

At a normal point, prescribe second metric derivatives and independent
two-jets. In a separate calculation the bundle connection is unitary,
zero at the point, and has arbitrary skew derivatives there.
"""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  GRPROOF_LOCAL_MAX_THREADS="2")
from random import Random
from fractions import Fraction as Q
import sympy as sp

I=range(4)
g=(-1,1,1,1)
checks=0
caught=set()


def test(residual):
    global checks
    if residual != 0:
        raise ArithmeticError(residual)
    checks+=1


def mutate(label,residual):
    if residual != 0:
        caught.add(label)


def composition(rng,z):
    # g_ij,k = 0. No restrictions on g_ij,kl beyond the pair symmetries.
    def draw():
        return Q(rng.randrange(-13,14))
    def sym():
        m=[[draw() for i in I] for j in I]
        return [[m[min(i,j)][max(i,j)] for j in I] for i in I]
    raw=[[sym() for j in I] for i in I]
    def G(i,j,k,l):
        return raw[min(i,j)][max(i,j)][k][l]
    # derivative k of Gamma^l_ab
    def dg(k,l,a,b):
        return g[l]*(G(l,b,a,k)+G(l,a,b,k)-G(a,b,l,k))/2
    # Independent normal-coordinate contraction of second metric derivatives.
    def ric(a,b):
        return sum(g[i]*(G(i,b,a,i)+G(i,a,b,i)-G(i,i,a,b)-G(a,b,i,i)) for i in I)/2
    c=[draw() for i in I]
    dc=[[draw() for i in I] for j in I]
    ddc=[sym() for b in I]
    def h(i,a,b):
        return ddc[b][i][a]-sum(dg(i,l,a,b)*c[l] for l in I)
    # V=e0, v=(-1,0,0,0), first derivative symmetric spatial.
    v=[-1,0,0,0]
    W=sym()
    for i in I:
        W[i][0]=W[0][i]=0
    d=sum(W[i][i] for i in I)
    ell=draw()
    de=[draw() for i in I]
    dde=sym()
    F=[[draw() for i in I] for j in I]
    def field(b,a):
        return (F[b][a]-F[a][b])*g[a]
    lam,mu=Q(11,7),Q(13,5)
    def dz(i,a,b):
        return (W[i][a]*c[b]+v[a]*dc[i][b]+W[i][b]*c[a]+v[b]*dc[i][a]-
                z*z*(a==b)*g[a]*(dc[i][0]+sum(W[i][k]*c[k] for k in I)))/2
    def rev(m,a,b):
        return m[a][b]-Q(g[a]*(a==b),2)*sum(g[k]*m[k][k] for k in I)
    divergence=[Q(0)]*4
    for i in I:
        Z=[[dz(i,a,b) for b in I] for a in I]
        D=[[-h(i,a,b)-h(i,b,a)+2*lam*rev(Z,a,b) for b in I] for a in I]
        for b in I:
            divergence[b]+=g[i]*rev(D,i,b)
    for b in I:
        wave=sum(g[i]*h(i,i,b) for i in I)
        rc=sum(ric(b,i)*g[i]*c[i] for i in I)
        e=sum(field(b,i)*de[i] for i in I)
        m=mu*ell*sum(field(b,i)*v[i] for i in I)
        direct=divergence[b]-4*sum(field(b,i)*(-de[i]+mu*v[i]*ell) for i in I)
        damp=2*sum(g[i]*dz(i,i,b) for i in I)
        residual=direct-(-wave-rc+lam*damp+4*(e-m))
        test(residual)
        mutate("Ricci sign",residual-2*rc)
        mutate("Maxwell derivative",residual+4*e)
        mutate("Maxwell algebraic term",residual-4*m)
        # Split formula tested against the derivative of Z, including
        # the timelike derivative arising from the moving splitting.
        u=-z*c[0]
        if b:
            spatial=dc[0][b]+d*c[b]+sum(W[b][i]*c[i] for i in I)
            correction=-z**2*(dc[b][0]+sum(W[b][i]*c[i] for i in I))
            test(damp-spatial-correction)
            mutate("freeze projection",damp-spatial+z**2*dc[b][0])
        else:
            divw=sum(dc[i][i]-u/z*W[i][i] for i in range(1,4))
            test(-z*damp-((2-z*z)*(-z*dc[0][0])+2*d*u+z*divw))
            mutate("double trace correction",z**3*dc[0][0])
    bottom=sum(g[i]*(-dde[i][i]+mu*(W[i][i]*ell+v[i]*de[i])) for i in I)
    test(bottom+sum(g[i]*dde[i][i] for i in I)-mu*(d*ell+de[0]))
    mutate("scalar divergence",mu*d*ell)


def flux(rng,z):
    # Pairing on real components. At the point g=diag(-1,1,1,1),
    # Christoffels and bundle connection vanish. Weight is normalized to 1.
    z=sp.Rational(z.numerator,z.denominator)
    def draw():
        return sp.Integer(rng.randrange(-5,6))
    def vec():
        return sp.Matrix([draw() for _ in I])
    def mat():
        return sp.Matrix(4,4,lambda i,j:draw())
    def sy():
        m=mat()
        return m+m.T
    def sk():
        m=mat()
        return m-m.T
    def contract(a,x):
        return sum((a[i]*x[i] for i in I),sp.zeros(4,1))
    u=vec()
    X=[vec() for i in I]
    u2=[sy() for i in I]
    domega=[[sk() for j in I] for i in I]
    DX=[[sp.Matrix([u2[k][i,j] for k in I])+domega[i][j]*u for j in I] for i in I]
    A=[sp.diag(2-z*z,1,1,1)]
    for i in range(1,4):
        a=sp.zeros(4)
        a[0,i]=a[i,0]=z
        A.append(a)
    dA=[[sy() for j in I] for i in I]
    b=mat()
    db=[mat() for i in I]
    h=vec()
    L=contract(A,X)+b*u
    dL=[contract(dA[i],X)+contract(A,DX[i])+db[i]*u+b*X[i] for i in I]
    lower=contract([mat() for _ in I],X)+mat()*u
    P0=lower-sum((g[i]*DX[i][i] for i in I),sp.zeros(4,1))
    # Differentiate the claimed fluxes directly before commuting anything.
    Du=DL=wave=comm=err=weight=boundary=0
    H=lower+sum((g[i]*h[i]*X[i] for i in I),sp.zeros(4,1))
    for i in I:
        wave+=g[i]*X[i].dot(X[i])
        Du-=g[i]*(DX[i][i].dot(u)+X[i].dot(X[i])+h[i]*X[i].dot(u))
        DL-=g[i]*(DX[i][i].dot(L)+X[i].dot(dL[i])+h[i]*X[i].dot(L))
        boundary+=g[i]*(h[i]*X[i].dot(b*u)+DX[i][i].dot(b*u)
                        +X[i].dot(db[i]*u+b*X[i]))
        for j in I:
            DL+=g[j]*(DX[i][j].dot(A[i]*X[j])+
                     X[j].dot((dA[i][i]+h[i]*A[i])*X[j])/2)
            weight-=g[j]*h[i]*X[j].dot(A[i]*X[j])/2
            comm+=g[i]*X[i].dot(A[j]*(domega[i][j]-domega[j][i])*u)
            err-=g[j]*X[j].dot(dA[i][i]*X[j])/2
        err+=g[i]*X[i].dot(contract(dA[i],X)+db[i]*u+b*X[i])
    test(P0.dot(u)-Du-wave-H.dot(u))
    res=P0.dot(L)-DL-H.dot(L)-err-comm-weight
    test(res)
    mutate("drop Hessian commutator",res+comm)
    mutate("reverse hA contraction",res+2*weight)
    mutate("reverse flux",res+2*DL)
    mutate("drop lower flux",res-boundary)
    mutate("drop gradient of symbol",res+sum(g[i]*X[i].dot(contract(dA[i],X)) for i in I))


if __name__=="__main__":
    rng=Random(108)
    for z in [Q(1,4),Q(1,2**16)]:
        for _ in range(8):
            composition(rng,z)
            flux(rng,z)
    if len(caught)!=11:
        raise ArithmeticError(sorted(caught))
    print("Curved local jets OK,",checks,"exact comparisons,",len(caught),"nonzero mutation residuals")
    print(", ".join(sorted(caught)))
    from south import certify
    certify()
