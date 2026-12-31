"""Recompute the cold odd l=2 equations (1)-(7) from differential data.

Run via python3 -B algebra/derive.py. Requires SymPy. All equalities are exact.
One intentionally perturbed derivation may be selected via --mutate.
"""
import argparse
from functools import lru_cache

from sympy import (
    Function, Matrix, Symbol, cancel, cos, diff, eye,
    factor, integrate, pi, sin, sqrt, symbols, zeros,
)

mutation = None


def zero(expr, label):
    for scalar in (list(expr) if isinstance(expr, Matrix) else [expr]):
        if cancel(scalar) != 0:
            raise ValueError(f"{label} failed, residual = {factor(scalar)}")
    print("ok", label)


def einstein():
    # Coordinates (t,x,y=cos(theta),phi), Z_phi=y(1-y^2).
    # Delta g_{y phi} = r^2 H(D_y Z_phi+D_phi Z_y).
    t, x, y, phi = co = symbols("t x y phi")
    q = range(4)
    r, a = [Function(s)(x) for s in ("r", "alpha")]
    kt, kx, H = [Function(s)(t, x) for s in ("k_t", "k_x", "H")]
    f = 1-y**2
    z = y*f
    g = Matrix.diag(-a**2, 1, r**2/f, r**2*f)
    gi = Matrix.diag(*[1/g[i,i] for i in q])
    dh = zeros(4)
    for i, val in enumerate([kt*z, kx*z, H*(diff(z,y)-diff(f,y)*z/f)]):
        dh[i,3] = dh[3,i] = r**2*val
    dgi = -gi*dh*gi

    @lru_cache(None)
    def chr1(which, i, j, k):
        b = dh if which else g
        return (diff(b[i,j],co[k])+diff(b[i,k],co[j])-diff(b[j,k],co[i]))/2

    @lru_cache(None)
    def G(i,j,k):
        return cancel(gi[i,i]*chr1(False,i,j,k))

    @lru_cache(None)
    def V(i,j,k):
        return cancel(gi[i,i]*chr1(True,i,j,k)+
                      sum(dgi[i,l]*chr1(False,l,j,k) for l in q))

    def ricci(i,j,linear):
        conn = V if linear else G
        val = sum(diff(conn(k,i,j),co[k])-diff(conn(k,i,k),co[j]) for k in q)
        pairs = [(V,G),(G,V)] if linear else [(G,G)]
        for ca, cb in pairs:
            val += sum(ca(k,k,m)*cb(m,i,j)-ca(k,j,m)*cb(m,i,k) for k in q for m in q)
        return cancel(val)

    # In a mixed axial entry delta G_{a phi}-8 pi p_T delta g_{a phi}
    # reduces to delta Ric_{a phi}-Ric_phi^phi delta g_{a phi}.
    angular_ricci = ricci(3,3,False)/g[3,3]
    fields = [cancel(ricci(i,3,True)-angular_ricci*dh[i,3]) for i in (0,1,2)]
    qt, qx = kt-diff(H,t), kx-diff(H,x)
    C = r**4/a*(diff(qt,x)-diff(qx,t))
    sign = -1 if mutation == "curl" else 1
    zero(2*r**2*fields[0]/z+a*diff(C,x)-4*r**2*qt, "(1) tA Einstein, arbitrary H")
    zero(2*r**2*fields[1]/z+sign*diff(C,t)/a-4*r**2*qx, "(1) xA Einstein, arbitrary H")
    # Unit-sphere tracefree tensor coefficient and its divergence.
    tensor = (diff(a*r**2*qx,x)-diff(r**2*qt/a,t))/(2*a)
    zero(fields[2]-f*tensor, "(1) AB tensor Einstein, arbitrary H")


def kinetic():
    # Mass shell in proper radial and angular coordinates. Use the triad
    # (l,b=n cross l) at one point of the sphere. LD=Z.p, p_t=-Hamiltonian.
    x, px, L = symbols("x p_x L")
    D, Zb, qt, qx, eps = symbols("D Z_b q_t q_x epsilon")
    r, a = [Function(s)(x) for s in ("r", "alpha")]
    E0 = sqrt(1+px**2+L**2/r**2)
    H0 = a*E0
    gi = Matrix.diag(-1/a**2, 1, 1/r**2, 1/r**2)
    dh = r**2*Matrix([[0,0,qt*D,qt*Zb],[0,0,qx*D,qx*Zb],
                      [qt*D,qx*D,0,0],[qt*Zb,qx*Zb,0,0]])
    pt = Matrix([-H0,px,L,0])
    vel = gi*pt
    # Differentiate g^ij p_i p_j + 1 in the metric and p_t at fixed p_i.
    ham1 = -(vel.T*dh*vel)[0]/(2*vel[0])
    zero(ham1+L*D*(qt+diff(H0,px)*qx), "(2) mass-shell Hamiltonian variation")
    # ADM angular momentum integrand on the slice is p_A/sqrt(det gamma).
    # Delta gamma trace is zero. At fixed spatial p,
    # delta(T_tA) - p_T h_tA is exactly -alpha delta j_A.
    kt = ham1.subs(px,0)
    E = E0.subs(px,0)
    dvel = (-gi*dh*vel+gi*Matrix([-ham1,0,0,0])).subs(px,0)
    zero(dvel[0], "(3) metric variation of particle p^t at p_x=0")
    zero(-kt*L/E-L**2*D*qt/E, "(3) shift subtraction in tA stress weight")
    P, dL = symbols("P dL")
    zero(diff((px+eps*P)*(L+eps*dL)/E0,eps).subs({eps:0,px:0})-P*L/E,
         "(3) xA stress variation before directional average")

    # Restrict derivatives of the Hamiltonian to a circular orbit.
    k, u, v, d, A0, R, en = symbols("k u v d alpha0 R e", positive=True)
    w = v**2
    Om = A0*v/R
    A = A0/en
    kx = (u-d)/R
    wx = (d-u)/(R*k**3)
    a1 = A0*k*w/R
    a2 = a1*k*w/R+A0*(kx*w/R+k*wx/R-k**2*w/R**2)
    rule = {diff(a,x,2):a2,diff(a,x):a1,diff(r,x,2):kx,diff(r,x):k,a:A0,r:R}
    def graph(expr):
        z = expr.subs(rule).subs({px:0,L:R*en*v})
        # At p=0, sqrt(1+e^2 v^2)=e. Insert u,k,e in terms of v
        # only after the ambient derivatives have been taken.
        return z.subs(1+en**2*v**2,en**2)
    def orbit(expr):
        return expr.subs({u:w/(1+2*w),k:1/sqrt(1+2*w),en:1/sqrt(1-w)})
    zero(graph(diff(H0,px)), "(2) circular radial velocity")
    zero(orbit(graph(diff(H0,x))), "(2) circular radial force")
    zero(graph(diff(H0,L))-Om, "(2) circular angular frequency")
    zero(graph(diff(H0,px,px))-A, "(2) H_pp")
    zero(Matrix([graph(diff(H0,x,px)),graph(diff(H0,L,px))]), "(2) vanishing p_x cross terms")
    zero(orbit(graph(diff(H0,x,L))+2*k*(1-w)*Om/R), "(2) H_xL")
    zero(orbit(R*en*v*graph(diff(H0,L,L))-(1-w)*Om), "(2) L H_LL")
    zero(orbit(A*graph(diff(H0,x,x))-A0**2/R**2*(d*(1+2*w)+w*(1-6*u))),
         "(2) A H_xx")

    # Ambient first jet of the scalar Hamiltonian transport equation.
    # Treat Jg as a second function. J commutes with x,p_x,L.
    lam, ell = symbols("Lambda ell")
    H, g, Jg = [Function(s)(x,px,L) for s in ("H", "g", "Jg")]
    ft, fx = [Function(s)(x) for s in ("q_t","q_x")]
    force = -L*D*(ft+diff(H,px)*fx)
    F = lam*g+diff(H,px)*diff(g,x)-diff(H,x)*diff(g,px)+diff(H,L)*Jg-force
    # Freeze all H derivatives AFTER differentiation.
    Hxx, HxL, HLL = symbols("Hxx HxL HLL")
    rules = {diff(H,x,x):Hxx,diff(H,x,L):HxL,diff(H,L,L):HLL,
             diff(H,px,px):A,diff(H,x,px):0,diff(H,L,px):0,
             diff(H,L):Om,diff(H,x):0,diff(H,px):0}
    mat = lambda z, jz: lam*z+Om*jz
    X, P, zeta = diff(g,px), -diff(g,x), diff(g,L)
    JX, JP, Jz = diff(Jg,px), -diff(Jg,x), diff(Jg,L)
    zero(F.subs(rules)-mat(g,Jg)-L*ft*D, "(2) generator")
    zero(diff(F,L).subs(rules)-mat(zeta,Jz)-ft*D-HLL*Jg+HxL*X, "(2) phase")
    zero(diff(F,px).subs(rules)-mat(X,JX)+A*(P-L*fx*D), "(2) radial position")
    sign = -1 if mutation == "jet" else 1
    zero(-diff(F,x).subs(rules)-mat(P,JP)-Hxx*X+sign*HxL*Jg+L*diff(ft,x)*D,
         "(2) radial momentum")
    # Along-graph derivative of generator, enforcing H_xx + L' H_xL=0.
    compatibility = diff(F,x)+ell*diff(F,L)
    lhs = mat(-P+ell*zeta,-JP+ell*Jz)+(HxL+ell*HLL)*Jg+(L*diff(ft,x)+ell*ft)*D
    zero((compatibility.subs(rules)-lhs).subs(Hxx,-ell*HxL), "(2) jet compatibility")


def angular():
    # Coordinates of T in the moving frame (n,l,b). A radial scalar odd
    # coefficient has precisely the two columns D=T_02 and E=T_12.
    xx, yy, zz, xy, D, E = symbols("T_nn T_ll T_bb T_nl D E")
    T = Matrix([[xx,xy,D],[xy,yy,E],[D,E,zz]])
    pairs = [(i,j) for i in range(3) for j in range(i,3)]
    def rotate(i,j):
        # Frame derivative moves column i to j and j to -i.
        M = zeros(3)
        M[j,i], M[i,j] = 1,-1
        DT = T*M-M*T
        return lambda f: sum(diff(f,T[a,b])*DT[a,b] for a,b in pairs)
    J, B, Th = rotate(0,1), rotate(0,2), rotate(1,2)
    zero(Matrix([J(D)-E,J(E)+D]), "(2) great-circle action on the odd columns")
    ang = Symbol("theta")
    def avg(f):
        return integrate(f,(ang,0,2*pi))/(2*pi)
    # Rotate l,b through theta at fixed n.
    G = Matrix([[1,0,0],[0,cos(ang),-sin(ang)],[0,sin(ang),cos(ang)]])
    rotT = G.T*T*G
    Da, Ea = rotT[0,2], rotT[1,2]
    Z = Matrix([D,-xy])
    zero((G[1:,1]*Da).applyfunc(avg)-Z/2, "(3) position current circle average")
    zero((G[1:,1]*Ea).applyfunc(avg), "(3) second column circle average")
    # Haar quadratic functional in units |T|^2/5, i.e. tracefree symmetric
    # projector. Differentiate a homogeneous quadratic twice to contract.
    def haar(f):
        ident = eye(3)
        def cov(i,j,k,l):
            return ((ident[i,k]*ident[j,l]+ident[i,l]*ident[j,k])/2
                    -ident[i,j]*ident[k,l]/3)
        return sum(diff(f,T[i,j],T[k,l])*cov(i,j,k,l)/2
                   for i,j in pairs for k,l in pairs)
    L = Symbol("L")
    a,b = [Function(s)(L) for s in ("a","b")]
    g = a*D+b*E
    F = L*D
    # Covariant horizontal/vertical canonical bracket on T^* S^2:
    # horizontal derivatives J,B and vertical derivatives d_L,L^{-1} Th.
    bracket = J(F)*diff(g,L)-diff(F,L)*J(g)+(B(F)*Th(g)-Th(F)*B(g))/L
    norm = haar(Z.dot(Z))
    zero(norm-1, "(3) projected Z norm")
    current = haar(bracket)/norm
    zeta = diff(g,L)
    n = 1 if mutation == "moment" else 2
    zero(current+diff(n*J(g)+L*J(zeta),D)/2,
         "(3) angular Poisson bracket, both copies of L")
    # Independent angular force check via trace reversal.
    w = Symbol("w")
    kernel = 2*((1-w*cos(ang))**2-(1-w)**2/2)
    zero(avg(kernel*Da)+2*w*D, "(A10) radial feedback D")
    zero(avg(kernel*Ea)-w**2*E/2, "(A10) radial feedback E")
    def projected_bracket(length,gE,zE):
        return current.xreplace({diff(b,L):zE,b:gE,L:length})
    return projected_bracket, haar(D**2)/norm, haar(D*E)/norm


def flux(averages):
    x = Symbol("x")
    a, r, C, qt, N, L, XD, XE = [Function(s)(x)
        for s in ("alpha","r","C","qt","N","L","X_D","X_E")]
    lam, om, e, PD, gE, zE = symbols("Lambda Omega e P_D g_E zeta_E")
    bracket, DD, DE = averages
    G = -2*gE-L*zE
    A = a/e
    rho = N*e/r**2
    # The radial test derivative yields -d_x of the projected position
    # moment. Add the independently integrated angular bracket.
    M = 8*pi*N*L
    j16 = 16*pi*(-diff(N*L*(DD*XD+DE*XE),x)+N*bracket(L,gE,zE))
    zero(j16+diff(M*XD,x)+8*pi*N*G, "(3) projected ADM variation")
    W = C+M*XD
    Wx = diff(W,x).subs(diff(C,x),4*r**2*qt/a+j16)
    zero(Wx-4*r**2*qt/a+8*pi*N*G, "(4) flux derivative, including cutoff")
    # Shear stress in the xA equation. Use p_T r^2=rho L^2/(2e^2).
    qx = Symbol("q_x")
    Q = rho*L*(DD*PD+DE*Symbol("P_E"))/e**2-rho*L**2*qx/(2*e**2)
    Q = Q.subs(PD,L*qx+(lam*XD-om*XE)/A)
    zero(Q-rho*L*(lam*XD-om*XE)/(2*e**2*A), "(3) invariant xA stress")
    qx = (lam*C+16*pi*a*r**2*Q)/(4*a*r**2)
    sign = -1 if mutation == "flux" else 1
    zero(qx-(lam*W-sign*M*om*XE)/(4*a*r**2), "(4) mixed equation")


def reduction(averages):
    a,e,r,u,d,v,k,tau,h,j,Y,Z = symbols("alpha e r u d v k tau h j Y Z")
    p, w = tau**2, v**2
    g0 = p+w
    lam, om = a*tau/r, a*v/r
    L, A, M = r*e*v,a/e,2*d*r*v  # M=8 pi N L
    HxL = -2*k*(1-w)*om/r
    HLL = (1-w)*om/L
    Hxx = a**2/r**2*(d*(1+2*w)+w*(1-6*u))/A
    D = Matrix([1,0])
    J = Matrix([[0,-1],[1,0]])
    mat = lam*eye(2)+om*J
    X = r*Matrix([v*Y,tau*Z])
    W = r**2*j
    qt = a*h/r
    # (4) and curl give q_x, q_t'.
    C = W-M*X[0]
    qx = (lam*W-M*om*X[1])/(4*a*r**2)
    qtx = a*C/r**4+lam*qx
    # (2) in the order g,zeta,P,radial momentum residual.
    inv = mat.inv()
    gen = inv*(-L*qt*D)
    zeta = inv*(-qt*D-HLL*J*gen+HxL*X)
    P = mat*X/A+L*qx*D
    radial = mat*P+Hxx*X-HxL*J*gen-L*qtx*D
    rows = (A*r/a**2*Matrix.diag(1/v,1/tau)*radial).applyfunc(cancel)
    t = 2*k*(1-w)*w/g0
    b = d*(1+4*w)-6*w*u
    c = d*(1+2*w-w**2/2)-6*w*u
    particles = rows.jacobian([Y,Z])
    drives = -rows.jacobian([h,j])
    zero(particles-Matrix([[p+b,-2*p],[2*w,p+c]]), "(5) particle block")
    zero(drives-Matrix([[t,1],[t,-w/4]]), "(5) metric forcing")
    zero(rows-particles*Matrix([Y,Z])+drives*Matrix([h,j]), "(5) no affine remainder")
    # k*d/dlog r = r*d/dx. Compute derivative of h and j using (4).
    Wx = 4*r**2*qt/a+2*M/L*averages[0](L,gen[1],zeta[1])
    fields = Matrix([k*(1-w)*h+r**2*qtx/a, Wx/r-2*k*j]).applyfunc(cancel)
    R = 2*d*w*(3/g0+(1-w)*(p-w)/g0**2)
    direct = fields.jacobian([h,j])
    coupling = fields.jacobian([Y,Z])
    zero(direct-Matrix([[k*(1-w),1+p/4],[4+R,-2*k]]), "(6) field and angular current terms")
    zero(coupling-Matrix([[-2*d*w,-d*w*p/2],[2*d*t*w,-2*d*t*p]]), "(6) radial feedback")
    zero(fields-direct*Matrix([h,j])-coupling*Matrix([Y,Z]), "(6) no affine remainder")
    # Do elimination with offsets kept independent, auditing formulas for
    # all B,C before using the profile-specific relation between them.
    B, C0 = symbols("B C_0")
    particles[0,0], particles[1,1] = p+B,p+C0
    Delta = (p+B)*(p+C0)+4*p*w
    sign = -1 if mutation == "det" else 1
    zero(particles.det()-(p+B)*(p+C0)-sign*4*p*w, "(5) determinant")
    s = Symbol("s")
    zero(Delta.subs(tau,s*v)/w**2-((s**2+B/w)*(s**2+C0/w)+4*s**2),
         "(A11) dimensionless determinant")
    reduced = direct+coupling*particles.adjugate()*drives/Delta
    T = 1+p/4-2*d*w*(C0+p*(1-w)-p*w*(p+B)/16)/Delta
    V = 4+R+2*d*t**2*(w*C0+5*p*w-p*(p+B))/Delta
    U = -2*d*w*t*(3*p+C0+p*(p+B-2*w)/4)/Delta
    zero(reduced-Matrix([[k*(1-w)+U,T],[V,-2*k-U]]), "(7) Schur complement, all entries")


def vacuum():
    # Exterior k=alpha, j=Psi/r, h=k*(r j_r+2j)/4. Test
    # the first row divided by a scalar factor against the RW operator.
    r,m,lam = symbols("r M Lambda")
    psi = Function("Psi")(r)
    f = 1-2*m/r
    w = m/(r*f)
    p = (lam*r)**2/f
    j = psi/r
    h = sqrt(f)*(r*diff(j,r)+2*j)/4
    first = sqrt(f)*(r*diff(h,r)-(1-w)*h)-(1+p/4)*j
    pot = f*(6/r**2-6*m/r**3)
    zero(4*f*first/r-f*diff(f*diff(psi,r),r)+(lam**2+pot)*psi, "exterior Regge-Wheeler equation")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", choices=["curl","jet","moment","flux","det"])
    mutation = parser.parse_args().mutate
    einstein()
    kinetic()
    averages = angular()
    flux(averages)
    reduction(averages)
    vacuum()
