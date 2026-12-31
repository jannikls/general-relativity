"""Stationary 4D axial dipole. Run with python3 -B axial_l1_solve.py."""
if not __debug__:
    raise RuntimeError("Assertions are required. Remove -O / PYTHONOPTIMIZE.")
import numpy as np
import sympy as s
from scipy.integrate import solve_bvp, quad
from scipy.special import hyp2f1, comb
from scipy.linalg import eigh


def zero(expr):
    assert s.factor(expr) == 0, expr


def symbolic():
    # The metric block is evaluated without dropping its w^2 term.
    r, x, P, G, g, R, N, L, w, v, dw, dv = s.symbols(
        'r x P G g R N L w v dw dv', positive=True)
    p = 1-x*x
    h = s.diag(L**2, R**2/p, R**2*p)
    a = R**2*p
    metric = s.diag(-N**2+a*w*w, L**2, R**2/p, a)
    metric[0,3] = metric[3,0] = -a*w
    zero(metric.det()+N**2*L**2*R**4)
    F = s.zeros(4)
    F[1,0], F[2,0], F[2,3] = P*x*dv, P*v, -P
    F = F-F.T
    U = (metric.inv()*F*metric.inv()).applyfunc(s.factor)
    zero(U[1,0]+P*x*dv/(L*N)**2)
    zero(U[2,0]+P*p*(v-w)/(R*N)**2)
    zero(U[2,3]-w*U[2,0]+P/R**4)
    # ADM extrinsic curvature and Maxwell action, per unit time
    K = s.zeros(3)
    K[0,2] = K[2,0] = -a*dw/(2*N)
    zero((h.inv()*K).trace())
    Lg = ((h.inv()*K)**2).trace()/(16*s.pi*G)
    Le = (F*U).trace()/(4*g**2) + P**2/(2*g**2*R**4)
    density = s.factor(2*s.pi*N*L*R**2*(Lg+Le))
    C, D, B = R**4/(6*G*N*L), 4*s.pi*P**2*R**2/(3*g**2*N*L), 8*s.pi*P**2*L/(3*g**2*N)
    zero(2*s.integrate(density,(x,-1,1))-C*dw**2-D*dv**2-B*(v-w)**2)
    # Surface charge computed using both patches.
    for sign in (-1,1):
        psi = P*(sign-x)-sign*P
        grav = K[0,2]/(8*s.pi*G*L)
        em = psi*P*x*dv/(g**2*N*L)
        zero(2*s.pi*R**2*s.integrate(grav+em,(x,-1,1))+C*dw+D*dv)
    # Linear magnetic Kerr-Newman exterior benchmark, RN lapse squared H.
    M, A, a0 = s.symbols("M A a0", positive=True)
    H = 1-2*M/r+A/r**2
    W = a0*(1-H)/r**2
    V = a0/r**2
    c, d, b = r**4/(6*G), A*r**2/(3*G), 2*A/(3*G*H)
    zero(s.diff(c*W.diff(r),r)-b*(W-V))
    zero(s.diff(d*V.diff(r),r)-b*(V-W))
    zero(-c*W.diff(r)-d*V.diff(r)-M*a0/G)
    # Dirac LLL. Normalization on dx dphi, symmetric patch.
    q, m, S, z = s.symbols("q m S z", positive=True)
    j = (q-1)/2
    logSx = -(j+m)/(2*(1-x))+(j-m)/(2*(1+x))
    zero(-p*logSx-m-j*x)
    zero(m*w+q/2*(w-v)*(-m/(j+1))-m*(w+q*v)/(q+1))
    zero(s.summation((r-j)**2,(r,0,q-1))-q*(q**2-1)/12)
    # Verify both chiralities have vanishing radial-shear spin matrix element.
    gamma1 = s.kronecker_product(s.Matrix([[0,1],[1,0]]),s.eye(2))
    gamma3 = s.kronecker_product(s.diag(1,-1),s.Matrix([[0,-s.I],[s.I,0]]))
    assert (gamma1*gamma3).extract([0,2],[0,2]) == s.zeros(2)
    # Bernoulli finite parts, two directions
    e, T = s.symbols("e T", positive=True)
    beta = s.Rational(1,2)+T*m*z/(2*s.pi)
    series = (s.exp(-e*beta)/(1-s.exp(-e))).series(e,0,2).removeO().expand()
    zero(2*series.coeff(e,0)/T+m*z/s.pi)
    zero(2*s.pi*series.coeff(e,1)/T**2+s.pi/(12*T**2)-m**2*z**2/(4*s.pi))
    # Radial Euler variations and the nonconstant total angular flux.
    t = s.Matrix([1,q])/(q+1)
    u = s.Matrix([1,-1])
    y = s.Matrix([w,v])
    pot = (B*(w-v)**2+S*L/N*((t.T*y)[0]-z)**2)/2
    grad = s.Matrix([pot.diff(w),pot.diff(v)])
    assert (grad-B*u*(w-v)-S*L/N*t*((t.T*y)[0]-z)).applyfunc(s.factor)==s.zeros(2,1)
    zero(sum(grad)-S*L/N*((t.T*y)[0]-z))
    lam = s.Symbol("lam", positive=True)
    Hm = s.diag(1,s.Rational(1,2))*(4*u*u.T+lam*t*t.T)
    zero(Hm.det()-2*lam)
    zero(Hm.trace()-6-lam*(2+q**2)/(2*(q+1)**2))
    zero(lam*t[1]**2/2-lam*q**2/(2*(q+1)**2))
    zero((g**2*(q**2-1)/(2*s.pi**2*q))*t[1]**2/2-
         g**2*q/(4*s.pi**2)*(q-1)/(q+1))
    # Odd hypergeometric solution F=r h(-r^2). Transform to Gauss ODE.
    mu = s.Symbol("mu")
    h0,h1,h2 = s.symbols('h0 h1 h2')
    zero((1+r*r)*(-6*r*h1+4*r**3*h2)-mu*r*h0
         +4*r*((-r*r)*(1+r*r)*h2+s.Rational(3,2)*(1+r*r)*h1+mu*h0/4))


def harmonics():
    x,wt = np.polynomial.legendre.leggauss(80)
    for q in (1,2,7,30,100):
        j = (q-1)/2
        k = np.arange(q)[:,None]
        m = k-j
        P = q/(4*np.pi)*comb(q-1,k)*((1-x)/2)**k*((1+x)/2)**(q-1-k)
        assert np.max(abs(2*np.pi*(P*wt).sum(axis=1)-1)) < 4e-12
        assert np.max(abs(2*np.pi*(P*x*wt).sum(axis=1)+m[:,0]/(j+1))) < 4e-12
        assert np.max(abs(P.sum(axis=0)*4*np.pi/q-1)) < 3e-14
        assert np.max(abs((m*P).sum(axis=0)*4*np.pi/q+j*x)) < 4e-12
        assert np.max(abs((m*m*P).sum(axis=0)*4*np.pi/q-j*j*x*x-j*(1-x*x)/2)) < 2e-10


def matrices(q,g,lines=False):
    lam = g*g*(q*q-1)/(2*np.pi**2*q)
    t = np.array([1.,q])/(1+q)
    if lines:
        t,lam = np.array([0.,1.]),g*g*q/(2*np.pi**2)
    K = np.diag([1.,2.])
    H = 4*np.array([[1.,-1.],[-1.,1.]])+lam*np.outer(t,t)
    return K,H,t,lam


def odd(r,mu):
    a,b = (1+np.sqrt(1+4*mu))/4,(1-np.sqrt(1+4*mu))/4
    h = hyp2f1(a,b,1.5,-r*r)
    return r*h,h-2*r*r*a*b/1.5*hyp2f1(a+1,b+1,2.5,-r*r)


def driven(q,g=1.,cut=5.,test=False,lines=False):
    """Odd finite throat. Right boundary normalized to J/C=1, v'=0."""
    K,H,t,lam = matrices(q,g,lines)
    mu,U = eigh(H,K)
    assert mu[0] > -1e-14
    assert abs(np.prod(mu)-2*lam)<1e-10
    force = np.array([-1.,0.])
    norms = np.array([odd(cut,h)[1] for h in mu])
    coef = (U.T@force)/norms

    def sol(r):
        r = np.atleast_1d(r)
        vals = np.array([odd(r,h) for h in mu])
        return np.vstack([U@(coef[:,None]*vals[:,i]) for i in range(2)])

    end = sol(cut)[:,0]
    assert np.max(abs(K@end[2:]-force))<2e-12
    assert np.max(abs(sol(0.)[:2]))<1e-14
    if test:
        def rhs(r,y):
            return np.vstack((y[2:],np.linalg.solve(K,H)@y[:2]/(1+r*r)))
        def bc(left,right):
            return np.r_[left[:2],K@right[2:]-force]
        for n in (33,79):
            mesh = np.linspace(0,cut,n)
            fit = solve_bvp(rhs,bc,mesh,np.zeros((4,n)),tol=2e-9,max_nodes=5000)
            assert fit.success
            grid = np.linspace(0,cut,407)
            assert np.max(abs(fit.sol(grid)-sol(grid)))<5e-9
            assert np.max(abs(fit.sol(grid,1)-rhs(grid,fit.sol(grid))))<2e-8
        def energy(r):
            y = sol(r)[:,0]
            return y[2:]@K@y[2:]+y[:2]@H@y[:2]/(1+r*r)
        assert abs(quad(energy,0,cut)[0]-force@end[:2])<2e-10
        delta = quad(lambda r:-lam*(t@sol(r)[:2,0])/(1+r*r),0,cut)[0]
        assert abs(delta-1-np.array([1,1])@K@sol(0)[2:,0])<2e-10
        assert 0 < -end[0] <= cut+1e-12
        assert np.max(abs(sol(grid)[0])) <= cut+1e-12
        assert np.max(abs(sol(grid)[1])) <= cut/np.sqrt(2)+1e-12
        if not lines:
            # Switch off only the sea term to reproduce the unscreened
            # profile residual. q=1 has no polarization.
            kn = -2*np.array([1.,1.])
            assert np.max(abs(H@kn+2*lam*t))<2e-12
            if q>1:
                assert np.linalg.norm(H@kn)>0
    return sol,mu


def closed_tests():
    # A finite-volume loop with a nonuniform exterior and a connection
    # to infinity. The mean subtraction is applied to the entire loop.
    rng = np.random.default_rng(42)
    for n in (16,45,91):
        eye = np.eye(n)
        d = np.roll(eye,-1,axis=0)-eye
        wt = np.exp(rng.normal(size=n))
        t = np.hstack((eye,9*eye))/10
        M = np.kron(np.diag([1.,2.]),np.einsum('ki,k,kj->ij',d,wt,d))
        M += np.kron([[1.,-1.],[-1.,1.]],np.diag(1/wt))
        M += np.einsum('ki,kl,lj->ij',t,np.diag(wt)-np.outer(wt,wt)/wt.sum(),t)
        vals = np.linalg.eigvalsh(M)
        assert abs(vals[0])<1e-12 and vals[1]>1e-4
        assert np.max(abs(M.sum(axis=1)))<1e-12
        M[0,0]+=1
        M[n,n]+=1
        assert np.linalg.eigvalsh(M)[0]>1e-5
        assert np.linalg.norm(np.linalg.solve(M,np.zeros(2*n)))==0
    # Finite Dirac sea including mixing. Compare spectral and
    # ground-energy finite differences, for two simultaneous sources.
    e = np.r_[-np.arange(1.,9.),np.arange(1.,9.)]
    m = rng.normal(size=(2,16,16))+1j*rng.normal(size=(2,16,16))
    m = (m+m.conj().transpose(0,2,1))/6
    U = m[:,:8,8:]/np.sqrt(e[None,8:]-e[:8,None])
    Q = 2*np.einsum('iab,jab->ij',U,U.conj()).real
    assert min(np.linalg.eigvalsh(Q))>0
    for v in ([1.,0.],[0.,1.],[1.,-1.]):
        X = np.einsum('i,ijk->jk',v,m)
        def E(z):
            return np.linalg.eigvalsh(np.diag(e)+z*X)[:8].sum()
        h = .001
        assert abs((E(h)+E(-h)-2*E(0))/h**2+v@Q@v)<2e-6


def main():
    symbolic()
    harmonics()
    closed_tests()
    print("q   eigenvalues     w(R) v(R)   (w+qv)/(1+q) at R   J(0)/J(R)")
    for q in (1,10,100,1000):
        sol,mu = driven(q,test=True)
        end = sol(5)[:,0]
        print(q,*(f"{a:.10g}" for a in (*mu,*end[:2],(end[0]+q*end[1])/(1+q),
                                        -np.array([1.,2.])@sol(0)[2:,0])))
    print("Axial tests passed.")


if __name__ == "__main__":
    main()
