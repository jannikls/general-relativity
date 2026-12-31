"""Four-dimensional order-two equations and controls. No inferred spinning branch."""
if not __debug__:
    raise RuntimeError("Assertions are required. Remove -O / PYTHONOPTIMIZE.")
from itertools import product
import numpy as np
import sympy as s
from scipy.integrate import quad, solve_ivp, solve_bvp
from axial_l1_solve import zero, driven


def tensor_checks(display=False):
    """Compute full Ricci and Maxwell residuals in (tau,rho,x,phi).
    Coefficients are arrays, not evaluations at a small nonzero spin.
    R_ab - 2(F_ac F_b^c - g_ab F^2/4) is in units r_e=P=1.
    """
    t,r,x,phi = coord = s.symbols('t r x phi')
    p,f = 1-x*x,1+r*r
    P2 = (3*x*x-1)/2
    w,v,n0,n2,l0,l2,k0,k2,d2,z = fn = [s.Function(a)(r) for a in
        'w v n0 n2 l0 l2 k0 k2 d2 z'.split()]
    n,l,k,d = n0+n2*P2,l0+l2*P2,k0+k2*P2,d2*p
    I = range(4)
    def clean(mat):
        return mat.applyfunc(s.factor)
    def pairs(o):
        return [(a,o-a) for a in range(o+1)]
    def triples(o):
        return [(a,b,c) for a,j in pairs(o) for b,c in pairs(j)]
    g = [s.diag(-f,1/f,1/p,p),s.zeros(4),
         s.diag(p*w**2-2*f*n,2*l/f,2*(k+d)/p,2*p*(k-d))]
    g[1][0,3] = g[1][3,0] = -p*w
    U = [g[0].inv()]
    for o in (1,2):
        U.append(clean(-U[0]*sum((g[a]*U[b] for a,b in pairs(o) if a),s.zeros(4))))
    A = [s.Matrix([0,0,0,-x]),s.Matrix([x*v,0,0,0]),s.Matrix([0,0,0,x*p*z])]
    F = [a.jacobian(coord).T-a.jacobian(coord) for a in A]
    root = [1,0,n+l+2*k]
    gamma, E, M = [],[],[]
    for o in range(3):
        def conn(i,j,h):
            return s.factor(sum(U[a][i,u]*(g[b][u,j].diff(coord[h])+
                                g[b][u,h].diff(coord[j])-g[b][j,h].diff(coord[u]))
                                for a,b in pairs(o) for u in I)/2)
        gamma.append([s.Matrix(4,4,lambda j,h:conn(i,j,h)) for i in I])
        for j in I:
            zero(sum(gamma[o][i][i,j] for i in I)-s.diff(root[o],coord[j]))
        def ric(i,j):
            return s.factor(sum(gamma[o][u][i,j].diff(coord[u])-
                 gamma[o][u][i,u].diff(coord[j]) for u in I)+sum(
                 gamma[a][u][i,j]*gamma[b][h][u,h]-gamma[a][u][i,h]*gamma[b][h][j,u]
                 for a,b in pairs(o) for u,h in product(I,repeat=2)))
        ricci = s.Matrix(4,4,ric)
        up = [clean(sum((U[a]*F[b]*U[c] for a,b,c in triples(j)),s.zeros(4))) for j in range(o+1)]
        T = sum((F[a]*U[b]*F[c].T+g[a]*(F[b]*up[c]).trace()/4 for a,b,c in triples(o)),s.zeros(4))
        E.append(clean(ricci-2*T))
        flux = sum((root[a]*up[b] for a,b in pairs(o)),s.zeros(4))
        M.append(s.Matrix([s.factor(sum(flux[u,j].diff(coord[u]) for u in I)) for j in I]))
    assert E[0]==s.zeros(4) and M[0]==s.zeros(4,1)
    expected = s.zeros(4)
    expected[0,3] = expected[3,0] = p*(f*w.diff(r,2)-4*(w-v))/2
    assert clean(E[1]-expected)==s.zeros(4)
    zero(M[1][0]+x*(v.diff(r,2)-2*(v-w)/f))
    assert M[1][1:]==[0,0,0] and M[2][:3]==[0,0,0]
    zero(M[2][3]-w*M[1][0]-x*((f*z.diff(r)).diff(r)-6*z-3*(n2+l2-2*k2)-v.diff(r)*w.diff(r)))
    # Components in the dt,dphi-w dt basis. Separate frame effects.
    E2 = E[2].copy()
    E2[0,0] = s.factor(E2[0,0]+2*w*E[1][0,3])
    assert E2==E2.T
    assert all(E2[i,j]==0 for i,j in product(I,repeat=2) if i!=j and {i,j}!={1,2})
    empty = {a:0 for a in fn[2:]}
    polar = {w:0,v:0}
    components = [E2[0,0]/f,f*E2[1,1],p*E2[2,2],E2[3,3]/p,E2[1,2]/x]
    # Compact equations in the paper, checked against the coordinate tensors.
    T = f*n.diff(r,2)+r*(3*n.diff(r)-l.diff(r)+2*k.diff(r))+4*k-2*l-(6*n2+4*z)*P2
    B = -(f*k.diff(r)).diff(r)+2*k+(6*k2+8*d2-4*z)*P2
    W,V,D = p*w.diff(r)**2/2,x*x*v.diff(r)**2,p*(w-v)**2/f
    a = n2+l2
    exprs = [T-W-V-D,-T-2*f*k.diff(r,2)+6*(l2-n2)*P2+W+V-D,
             B-(f*d.diff(r)).diff(r)+3*(2*x*x-1)*a-V+D,
             B+(f*d.diff(r)).diff(r)+3*x*x*a-W-V-D,
             -4*d2.diff(r)-3*k2.diff(r)-3*n2.diff(r)+2*z.diff(r)
             +(3*r*(l2-n2)+2*(v-w)*v.diff(r))/f]
    for expr,compact in zip(components,exprs):
        zero(expr-compact)
        expr = s.cancel(expr)
        assert s.degree(expr,x)<=2 and expr.subs(x,-x)==expr
        even = s.factor(expr.subs(polar).doit())
        forced = s.factor(expr.subs(empty).doit())
        zero(expr-even-forced)
        if display:
            print("linear even:",s.collect(s.expand(even),x))
            print("quadratic forcing:",s.collect(s.expand(forced),x))
    # Independent focusing, null direction (1/f,1,0,w/f).
    source = (components[0]+components[1])/f
    zero(source.subs(empty).doit()+2*p*(v-w)**2/f**2)
    zero(source.subs(polar).doit().subs({n2:0,l2:0,k2:0,d2:0,z:0}).doit()+2*k0.diff(r,2))
    # Exact rotating extremal magnetic near-horizon geometry expanded at fixed flux
    kn = dict(zip(fn,[-2*r,-2*r,s.Rational(2,3),s.Rational(1,3),
                      s.Rational(2,3),s.Rational(1,3),1,0,-s.Rational(1,2),-1]))
    for tensor in E+M:
        for val in tensor:
            zero(val.subs(kn).doit())
    # An even, regular homogeneous quadrupole changes clocked transit.
    Y = 1+r*s.atan(r)
    extra = dict(zip(fn,[0,0,0,-1/(3*f),0,1/(3*f),0,Y,0,3*Y/2]))
    for tensor in E+M:
        for val in tensor:
            zero(val.subs(extra).doit())
    # No axial excitation, no independent polar excitation
    for tensor in E+M:
        for val in tensor:
            zero(val.subs(dict.fromkeys(fn,0)).doit())
    if display:
        print("null",s.factor(source))
    return True


def line_identities():
    """On-shell consistency of the driven leading large-q system.
    Differentiate on the first-order solution manifold."""
    r,a,w,v,W,V,k,h,z,u,c,b = s.symbols('r a w v W V k h z u c b')
    f = 1+r**2
    D = (v-w)**2/f
    S = (2*D+W**2/2)/3
    K = (8*k+3*S-4*z-2*V**2/3+W**2/6-2*r*h)/f
    Z = (6*z+3*S-6*k+V*W-a*v*(v-w)/f-2*r*u)/f
    diff = (2*f*K+4*(a*v**2/f-D)/3)/6
    n,l = (S-diff)/2,(S+diff)/2
    C = -(2*D+a*v**2/f)/(3*f)
    gen = {r:1,w:W,v:V,W:4*(w-v)/f,V:(2*(v-w)+a*v)/f,
           k:h,h:K,z:u,u:Z,c:b,b:C}
    def der(expr):
        return s.factor(sum(y*expr.diff(x) for x,y in gen.items()))
    # rx and tt quadrupole are independent checks of current and stress.
    zero(-3*h-3*der(n)+2*u+(3*r*diff+2*(v-w)*V)/f)
    zero(f*der(der(n))+r*(3*der(n)-der(l)+2*h)+4*k-2*l-6*n-4*z+
         W**2/3-2*V**2/3+2*D/3-2*a*v**2/(3*f))
    # Angular monopole is a first integral
    zero(der(-f*C-2*r*b+2*c-V**2/3-W**2/6))
    # Electrovac, angular gauge d=0
    kn = {w:-2*r,v:-2*r,W:-2,V:-2,a:0,k:-1,h:0,z:-2,u:0,c:1,b:0}
    for expr in [K,Z,C,diff,S-s.Rational(2,3)]:
        zero(expr.subs(kn))
    # Magnetic action variation at fixed A_t, with Psi_x<0
    x,P,g = s.symbols('x P g', positive=True)
    At = P*x*v
    charge = P*At/(s.pi*f)
    azimuth = s.diff(At**2/(2*s.pi*f),x)
    zero(g**2*(azimuth-w*charge)/(2*s.pi*P)-g**2*P*x*v*(v-w)/(2*s.pi**2*f))


def box(q,cut=5.,g=1.,tol=1e-9,profile=None):
    """Fixed central clock, even cuts at +-cut, no quadrupole of
    angular metric or flux at cuts. Outputs per (J/C)^2."""
    axial,_ = driven(q,g,cut,test=True,lines=True)
    a = g*g*q/(4*np.pi**2)
    def forcing(r):
        w,v,W,V = axial(r)
        f = 1+r*r
        D = (w-v)**2/f
        A = a*v*v/f
        S = (2*D+W*W/2)/3
        return f,D,A,S,W,V,w,v
    def monopole(r,y):
        k,h,H,b = y
        f,D,A,S,W,V,w,v = forcing(r)
        return np.hstack([h,-(2*D+A)/(3*f),b,
                         2*((A+W**2+V**2+2*D)/3-2*r*h-4*k)]).ravel()
    W,V = axial(0)[2:,0]
    mono = solve_ivp(monopole,[0,cut],[W*W/12+V*V/6,0.,0.,0.],
                     dense_output=True,method="DOP853",rtol=tol/10,atol=tol/50)
    assert mono.success
    def rhs(r,y):
        k,h,z,u = y
        f,D,A,S,W,V,w,v = forcing(r)
        return np.vstack([h,(8*k+3*S-4*z-2*V*V/3+W*W/6-2*r*h)/f,
                          u,(6*z+3*S-6*k+V*W-a*v*(v-w)/f-2*r*u)/f])
    def ends(y,b):
        return np.r_[y[1],y[3],b[0],b[2]]
    mesh = np.linspace(0,cut,41)
    even = solve_bvp(rhs,ends,mesh,np.zeros((4,len(mesh))),tol=tol,max_nodes=5000)
    assert even.success
    r = np.linspace(0,cut,213)
    f,D,A,S,W,V,w,v = forcing(r)
    k,h,H,b = mono.sol(r)
    if profile is not None:
        profile.extend(h.tolist())
    assert np.max(abs((2*D+A)/3-2*r*h+2*k-V*V/3-W*W/6))<5*tol
    assert np.max(abs(even.sol(r,1)-rhs(r,even.sol(r))))<10*tol
    # Direct finite differences of reconstructed fields. No derivatives
    # supplied by collocation are used in these tensor residuals.
    def fields(r):
        f,D,A,S,W,V,w,v = forcing(r)
        k0,_,H0,_ = mono.sol(r)
        k2,_,z,_ = even.sol(r)
        diff = (2*f*rhs(r,even.sol(r))[1]+4*(A-D)/3)/6
        return np.array([w,v,H0/(2*f),(S-diff)/2,(S+diff)/2,k0,k2,z])
    pts = np.linspace(.08,.94,13)*cut
    step = .006*cut
    m2,m1,y,p1,p2 = [fields(pts+i*step) for i in (-2,-1,0,1,2)]
    yp = (m2-8*m1+8*p1-p2)/(12*step)
    ypp = (-m2+16*m1-30*y+16*p1-p2)/(12*step**2)
    w,v,n0,n2,l2,k0,k2,z = y
    W,V,N0,N2,L2,K0,K2,Z = yp
    ww,vv,nn0,nn2,_,kk0,kk2,zz = ypp
    ff = 1+pts**2
    checks = [ff*ww-4*(w-v),ff*vv-2*(v-w)-a*v,
              ff*zz+2*pts*Z-6*z-3*(n2+l2-2*k2)-V*W+a*v*(v-w)/ff,
              -3*K2-3*N2+2*Z+(3*pts*(l2-n2)+2*(v-w)*V)/ff]
    for x in (-.96,-.3,0.,.61,.85):
        Y,p = (3*x*x-1)/2,1-x*x
        T = (ff*(nn0+Y*nn2)+pts*(3*(N0+Y*N2)+N0-Y*L2+2*(K0+Y*K2))
             +4*(k0+Y*k2)+2*n0-2*l2*Y-(6*n2+4*z)*Y)
        B = (-ff*(kk0+Y*kk2)-2*pts*(K0+Y*K2)+2*(k0+Y*k2)+(6*k2-4*z)*Y)
        J,U,I = p*W**2/2,x*x*V**2,p*(w-v)**2/ff
        matter = x*x*a*v**2/ff
        checks.extend([T-J-U-I-matter,
                     -T-2*ff*(kk0+Y*kk2)+6*(l2-n2)*Y+J+U-I-matter,
                     B+3*(2*x*x-1)*(n2+l2)-U+I,
                     B+3*x*x*(n2+l2)-J-U-I])
    err = np.max(np.abs(checks))
    assert err < 5e-7, err
    def transit(r):
        f,D,A,*_ = forcing(r)
        diff = (2*f*rhs(r,even.sol(r))[1]+4*(A-D)/3)/6
        return ((diff-mono.sol(r)[2]/f)/f).item()
    transit2 = 2*quad(transit,0,cut,epsabs=tol,epsrel=tol)[0]
    # Round-trip time / 2 on the axial emitter clock, normalized
    # to the static redshift factor R_e sqrt(f_cut).
    diff = (2*f[-1]*rhs(cut,even.sol(cut))[1].item()+4*(A[-1]-D[-1])/3)/6
    n_end = H[-1]/(2*f[-1])+(S[-1]-diff)/2
    measured = transit2+2*np.arctan(cut)*n_end
    def exact_path(r,e):
        f,D,A,S,*_ = forcing(r)
        diff = (2*f*rhs(r,even.sol(r))[1]+4*(A-D)/3)/6
        l,n = (S+diff-mono.sol(r)[2]/f)/2,(S-diff+mono.sol(r)[2]/f)/2
        return (np.sqrt((1+2*e*l)/(1+2*e*n))/f).item()
    def clock(e):
        return 2*np.sqrt(1+2*e*n_end)*quad(exact_path,0,cut,args=(e,),epsabs=1e-12,epsrel=1e-12)[0]
    step = 1e-4
    assert abs((clock(step)-clock(-step))/(2*step)-measured)<1e-8
    # Check null focusing by direct quadrature
    def foc(r):
        f,D,A,*_ = forcing(r)
        return ((2*D+A)/(3*f)).item()
    assert abs(h[-1]+quad(foc,0,cut)[0])<tol
    return np.array([k[0],h[-1],*even.sol(0)[::2],transit2,measured])


def controls():
    R,G,q,L,chi,r = s.symbols('R G q L chi r',positive=True)
    k = R**3/G
    E = k/L**2-q/(8*L)
    star = 16*k/q
    zero(E.diff(L).subs(L,star))
    zero(E.diff(L,2).subs(L,star)-q/(8*star**3))
    zero(E.subs(L,star)+G*q*q/(256*R**3))
    shape = G*q*(1+r*s.atan(r))/(4*s.pi*R**2)
    zero(shape.diff(r,2)-G*q/(2*s.pi*R**2*(1+r*r)**2))
    zero(s.limit(shape.diff(r),r,s.oo)-2*R/star)
    X = s.sqrt((1+s.sqrt(1+4*chi**2))/2)
    zero(X**2-1-chi**2/X**2)
    def c2(expr):
        return expr.series(chi,0,3).removeO().expand().coeff(chi,2)
    zero(c2(2*R*X/G)-R/G)
    zero(c2(X*(X**2+chi**2/X**2))-s.Rational(5,2))
    a,b,c = s.symbols('a b c')
    L2 = star*(a-b)
    trial = k*(1+a*chi**2)/L**2-q*(1+b*chi**2)/(8*L)+c*chi**2
    zero(c2(trial.diff(L).subs(L,star+L2*chi**2)))
    zero(c2(trial.subs(L,star+L2*chi**2))-k*(a-2*b)/star**2-c)
    T2,U1,Y,Z,B = s.symbols('T2 U1 Y Z B')
    t = (-s.pi/(12*(s.pi+chi**2*T2)**2)+chi**2*U1**2/(4*s.pi)
         +(chi**2*B-(Y+chi**2*Z)**2)/(48*s.pi))
    zero(c2(t)-T2/(6*s.pi**2)-U1**2/(4*s.pi)-(B-2*Y*Z)/(48*s.pi))
    zero(-s.pi/(12*s.pi**2)+1/(48*s.pi)+1/(16*s.pi))
    # Sadhukhan, arXiv:2610.09847v2, including (5.22), A_phi=P*x.
    x,w,v = s.symbols('x w v', real=True)
    f = 1+r**2
    P = q/2
    stress = q*(2*r**2-1)*(1-x*x)*(v-w)/(96*s.pi**2*R**4*f**2)
    action_current = s.diff(stress/P,x)
    work = 2*s.pi*R**4*s.integrate(-w*stress-P*x*v*action_current,(x,-1,1))
    zero(work-q*(2*r**2-1)*(v-w)**2/(36*s.pi*f**2))
    zero(work.subs({v:0,r:0,w:1})+q/(36*s.pi))
    angular = 2*R**2*(v-w)**2/(3*G*f)
    zero(work/angular-G*q*(3*r*r/f-1)/(24*s.pi*R**2))
    assert 1-2.408/(12*np.pi**2)>.979
    for Q in (10,100,1000):
        radius = np.sqrt(np.pi)*Q
        ell = 16*radius**3/Q
        assert np.isclose(radius**3/ell**2-Q/(8*ell),-Q**2/(256*radius**3),rtol=1e-13,atol=0.)
        assert abs(quad(lambda x:1/(1+x*x)**2,-np.inf,np.inf)[0]-np.pi/2)<1e-12
        assert abs(quad(lambda x:x*x/(1+x*x)**2,-np.inf,np.inf)[0]-np.pi/2)<1e-12
    f = 1+r*r
    dt = s.Rational(2,3)*(r/f+s.atan(r)*(1-1/f))
    zero((dt+2*s.atan(r)/(3*f)).diff(r)-4/(3*f*f))
    assert abs(quad(lambda x:4/(3*(1+x*x)**2),0,5)[0]-2*np.arctan(5)/78-float(dt.subs(r,5)))<1e-12
    h = .0001
    assert abs(2*(np.sqrt((1+np.sqrt(1+4*h*h))/2)-1)/h**2-1)<1e-7


def main():
    controls()
    tensor_checks()
    line_identities()
    print("q   k0(0) k0'(R) k2(0) z(0) coordinate and clock time coefficients (box)")
    for q in (10,100,1000):
        y = box(q)
        y2 = box(q,tol=1e-10)
        assert np.max(abs(y-y2))<5e-8
        print(q,*(f"{v:.10g}" for v in y))
    print("Second-order tests passed.")


if __name__ == "__main__":
    main()
