if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Four-dimensional symbolic derivations. Run with python3 -B massive_scc_r2_raw.py."""
import sys
from pathlib import Path
from itertools import product, combinations

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as sp
from grproof.verify_kit import einstein

D, I = sp.diff, sp.I
s, Q, L = sp.symbols("s Q Lambda", real=True)
checks = 0


def zero(expr, label):
    global checks
    error = sp.cancel(expr)
    if error != 0:
        error = sp.simplify(sp.trigsimp(error))
    if error != 0:
        raise ArithmeticError(f"{label} failed: {error}")
    checks += 1


def box(inv, vol, coords, f):
    return sum(D(vol * inv[i, j] * D(f, coords[j]), coords[i])
               for i, j in product(range(4), repeat=2)) / vol


def sphere():
    u, v, theta, az = X = sp.symbols("u v theta az", real=True)
    r, S, f = [sp.Function(t)(u, v) for t in ("r", "S", "phi")]
    F = sp.exp(S)
    g = sp.diag(0, 0, r**2, r**2 * sp.sin(theta)**2)
    g[0, 1] = g[1, 0] = -F/2
    inv, vol = g.inv(), F*r**2*sp.sin(theta)/2
    zero(g.det()+vol**2, "volume")
    # Use the full 4x4 Christoffel -> Riemann -> Ricci -> Einstein contraction.
    E = einstein(g, X)
    field = sp.zeros(4)
    field[0, 1] = Q*F/(2*r**2)
    field[1, 0] = -field[0, 1]
    raised = inv*field*inv
    for i, j, k in combinations(range(4), 3):
        zero(D(field[i,j],X[k])+D(field[j,k],X[i])+D(field[k,i],X[j]), "dF")
    for j in range(4):
        zero(sum(D(vol*raised[i,j],X[i]) for i in range(4)), "Maxwell divergence")
    ff = sum(raised[i,j]*field[i,j] for i,j in product(range(4), repeat=2))
    df = sp.Matrix([D(f,x) for x in X])
    stress = 2*(field*inv*field.T-g*ff/4 + df*df.T-g*((df.T*inv*df)[0]+s*f**2)/2)
    R = E + L*g - stress
    KG = box(inv,vol,X,f)-s*f
    targets = [D(r,u,u),D(r,v,v),D(r,u,v),D(S,u,v),D(f,u,v)]
    sol = sp.solve([R[0,0],R[1,1],R[0,1],R[2,2],KG], targets, dict=True, simplify=False)
    if len(sol) != 1 or set(sol[0]) != set(targets):
        raise ArithmeticError("underdetermined double-null equations")
    laws = {k:sp.factor(h) for k,h in sol[0].items()}
    for h in list(R)+[KG]:
        zero(h.xreplace(laws), "all Einstein and KG components")
    ru, rv, fu, fv = D(r,u),D(r,v),D(f,u),D(f,v)
    mixed = [-ru*rv/r-F*(1-Q**2/r**2-(L+s*f**2)*r**2)/(4*r),
             2*ru*rv/r**2+F*(1-2*Q**2/r**2)/(2*r**2)-2*fu*fv,
             -(ru*fv+rv*fu)/r-F*s*f/4]
    for k,h in zip(targets[2:],mixed):
        zero(laws[k]-h, "mixed system")
    mass = r*(1+4*ru*rv/F+Q**2/r**2-L*r**2/3)/2
    for x,y in [(u,v),(v,u)]:
        C = D(r,x,x)-D(S,x)*D(r,x)+r*D(f,x)**2
        zero(C.xreplace(laws),"Raychaudhuri")
        zero(F*D(D(r,x)/F,x)+r*D(f,x)**2-C,"affine constraint")
        err = D(C,y).xreplace({D(r,x,x,y):D(mixed[0],x)})
        zero(err.xreplace(dict(zip(targets[2:],mixed)))+D(r,y)*C/r,"constraint propagation")
        flux = r**2*(s*f**2*D(r,x)/2-2*D(r,y)*D(f,x)**2/F)
        zero(D(mass,x).xreplace(laws)-flux,"renormalized Hawking flux")
    for key in targets:
        print(key, "=",laws[key])
    J1 = r*fu+ru*f
    zero(D(J1,v).xreplace(laws)-(laws[D(r,u,v)]-r*F*s/4)*f,"integrated scalar transport")
    zero((J1/r)*fv-ru*D(f**2,v)/(2*r)-fu*fv,"lapse cancellation")
    zero(D(r*fv,u).xreplace(laws)+rv*fu+r*F*s*f/4,"ingoing derivative transport")
    print("PASS 4D geometry, Maxwell, KG, null constraints and both mass laws")


def homogeneous():
    # r'=-B/r, d/dt=(B/R)d/dtau, R=r^2. Work before setting Q=mu=1.
    R,B,Z,f,P = variables = sp.symbols("R B Z phi P", positive=True)
    E = R*Z/Q**2
    H = E*(1-(L+s*f**2)*R)-Z
    W = 1-P**2+H
    rhs = [-2*R,H*B,Z*(W-2*H),P,-H*P-E*R*s*f]
    def tau(expr):
        return sum(D(expr,x)*y for x,y in zip(variables,rhs))
    def t(expr):
        return B/R*tau(expr)
    F, r, St = 4*B**2*Z/Q**2, sp.sqrt(R), B/R*W
    zero(t(F)-F*St,"log lapse")
    zero(t(t(r))-St*t(r)+r*t(f)**2,"homogeneous constraint")
    zero(t(t(r))+t(r)**2/r+F*(1-Q**2/R-(L+s*f**2)*R)/(4*r),"homogeneous r")
    zero(t(t(f))+2*t(r)*t(f)/r+F*s*f/4,"homogeneous KG")
    zero(t(St)-2*t(r)**2/R-F*(1-2*Q**2/R)/(2*R)+2*t(f)**2,"homogeneous lapse")
    C = (1+P**2+Z)/P
    e = R*(1-R*f**2)
    drift = (-Z**2*e-(P**2-Z-1)*Z*(e+R**2*f/P))/P
    zero(tau(C).subs({Q:1,s:1,L:0})-drift,"invariant drift")
    print("PASS full homogeneous reduction and electric Kasner invariant drift")


def rotation():
    # x=cos(theta). Keep both structure functions arbitrary during inversion.
    t,r,x,az = X = sp.symbols("t r x az")
    a,w,m,Xi,l = sp.symbols("a omega m Xi lambda")
    A, z, rho = r**2+a**2, 1-x**2, r**2+a**2*x**2
    delta,Y = sp.Function("Delta")(r),sp.Function("Y")(x)
    b,c = sp.Matrix([1,0,0,-a*z/Xi]),sp.Matrix([a,0,0,-A/Xi])
    g = (-delta*b*b.T+z*Y*c*c.T)/rho+sp.diag(0,rho/delta,rho/(z*Y),0)
    vol = rho/Xi
    zero(g.det(method="berkowitz")+vol**2,"rotating determinant")
    inv = g.inv(method="DM").applyfunc(sp.factor)
    R,S = sp.Function("R")(r),sp.Function("S")(x)
    mode = sp.exp(I*(m*az-w*t))*R*S
    V = (A*w-a*Xi*m)**2/delta-s*r**2-l
    U = l-s*a**2*x**2-(a*z*w-Xi*m)**2/(z*Y)
    radial = D(delta*D(R,r),r)+V*R
    angular = D(z*Y*D(S,x),x)+U*S
    zero(rho*(box(inv,vol,X,mode)/mode-s)-radial/R-angular/S,"4D KN(dS) separation")
    M = sp.Symbol("M")
    zero((A*(1-L*r**2/3)-2*M*r+Q**2).subs(a,0)/r**2
         -(1-2*M/r+Q**2/r**2-L*r**2/3),"RN(dS)")
    # Regge-Wheeler reduction for the spherical projection, x*=r_star.
    ell = sp.Symbol("ell")
    d0 = sp.Function("D0")(r)
    psi = sp.Function("psi")(r)
    rr = radial.subs({a:0,delta:r**2*d0,R:psi/r,l:ell*(ell+1)}).doit()
    U0 = d0*(s+D(d0,r)/r+ell*(ell+1)/r**2)
    zero(d0*rr/r-d0*D(d0*D(psi,r),r)-(w**2-U0)*psi,"spherical wave potential")
    gamma = sp.Symbol("gamma")
    for sign in (-1,1):
        T = sp.Function("gauge")(r)
        amp = sp.Function("f")(r)
        zeta = sign*gamma*A/delta
        # Radial equation after R=exp(sigma gamma r*) f, r*'=A/Delta.
        raw = radial.subs({w:-I*gamma,m:0,R:T*amp}).doit()
        raw = raw.xreplace({D(T,r,2):T*(D(zeta,r)+zeta**2),D(T,r):T*zeta})
        zero(raw/T-delta*D(amp,r,2)-(D(delta,r)+2*sign*gamma*A)*D(amp,r)
             -(sign*gamma*D(A,r)-s*r**2-l)*amp,"radial gauge")
    zero(Y*angular.subs({w:-I*gamma,m:0})-Y*D(z*Y*D(S,x),x)
         -(Y*(l-s*a**2*x**2)+a**2*z*gamma**2)*S,"imaginary angular ODE")
    # The same Lagrange identity handles complex frequencies without conjugation.
    B = sp.Function("B")(r)
    W = delta*(R*D(B,r)-B*D(R,r))
    zero(D(W,r)-R*(D(delta*D(B,r),r)+V*B)+B*radial,"Wronskian")
    h = sp.Symbol("h")
    b1,b2 = sp.Matrix([1,-I*h]),sp.Matrix([1,I*h])
    zero(sp.Matrix.hstack(b1,b2).det()-2*I*h,"horizon flux basis")
    entries = sp.symbols("p:8")
    mat,source = sp.Matrix(2,2,entries[:4]),sp.Matrix(2,2,entries[4:])
    def wr(y,z):
        return y[0]*z[1]-y[1]*z[0]
    transfer = sp.Matrix([[wr(source[:,j],mat[:,1])/mat.det() for j in range(2)],
                          [wr(mat[:,0],source[:,j])/mat.det() for j in range(2)]])
    for entry in mat*transfer-source:
        zero(entry,"Wronskian transfer")
    zero(transfer.det()-source.det()/mat.det(),"scattering determinant")
    tr,ref,ct,cr = sp.symbols("T R Tc Rc")
    zero(wr(tr*b1+ref*b2,ct*b2+cr*b1)-2*I*h*(tr*ct-ref*cr),"real current")
    print("PASS raw KN(dS) metric separation, radial gauges, connection matrix and flux")


def recurrence():
    x, n, z, c, b = sp.symbols("x n z c b")
    b = sp.Rational(63, 64)
    d = -4-b
    L0 = 1/(d*d-4*b-3)
    C = (1-d)/2
    D0 = C*(3-b)/(b-d)
    P = x*(1-x)*(D0-x)
    r = (3*C+d*x)/(C+x)
    h = 1/(2*L0*(b-d))
    Delta = -L0*(r-b)*(r-1)*(r-3)*(r-d)
    zero(Delta/D(r,x)**2-P/h,"c chart")
    A = 1/(2*L0*(1-b)*(1-d))
    B = 9/(2*L0*(3-b)*(3-d))
    H = b*b/(L0*(1-b)*(3-b)*(b-d))
    E = A-H
    U = D0*A-H
    N = (1+D0)*B+U
    w = -B/x+A/(1-x)-H/(D0-x)
    T = -B/x-A/(1-x)+H/(D0-x)
    zero(D(r,x)*r**2/Delta-T,"tortoise residues")
    q = 18*L0*h-D0/C
    zero(D(P,x)/(C+x)-2*P/(C+x)**2-2*h*L0*r**2-x+q,"conformal shift")
    zero(P*(w*w-T*T)+4*B*(U-E*x),"quadratic gauge")
    zero(D(P*w,x)-N+2*(B+E)*x,"linear gauge")
    l = sp.Symbol("angular")
    F = sp.Function("F")(x)
    G = sp.Function("G")(x)
    a = 1/(C+x)+z*w
    raw = D(Delta*D(G*F,x)/D(r,x),x)/D(r,x)-(z*z*r**4/Delta+l+s*r*r)*G*F
    raw = raw.xreplace({D(G,x):a*G,D(G,x,x):(a*a+D(a,x))*G})
    op = D(P*D(F,x),x)+2*z*P*w*D(F,x)+(x-q-h*l+z*D(P*w,x)+z*z*P*(w*w-T*T))*F
    zero(h*raw/G-op-h*(2*L0-s)*r*r*F,"regular power series equation")
    def coeff(j):
        return sp.Poly(sp.cancel(op.subs(F,x**j).doit()),x).as_dict()
    # Coefficients in row n with the common monomial x^n removed.
    for j in [-1,0,1]:
        k=n+j
        poly=sp.Poly(sp.cancel(k*(k-1)*P+k*x*(D(P,x)+2*z*P*w)
                        +x*x*(x-q-h*l+z*D(P*w,x)+z*z*P*(w*w-T*T))),x)
        target=[(n-2*B*z)*(n-2*E*z),
                -((1+D0)*n*(n+1)+q+h*l-(2*n+1)*N*z+4*B*U*z*z),
                D0*(n+1)*(n+1-2*B*z)][j+1]
        zero(poly.nth(2-j)-target,"three diagonals")
    # Spiral current for arbitrary complex coefficients.
    a,j,k,V,W,B0,B1,X,Y,H1,H2=sp.symbols("a j k V W B0 B1 X Y H1 H2",real=True)
    P=a+I
    J=j+I*k
    u=X+I*Y
    v=H1+I*H2
    current=sp.re(P*v*sp.conjugate(u))+B0*u*sp.conjugate(u)
    flow=[sp.re(J*v),sp.im(J*v),sp.re((V+I*W)*u),sp.im((V+I*W)*u),B1]
    deriv=sum(D(current,x)*p for x,p in zip([X,Y,H1,H2,B0],flow))
    zero(deriv-(a*j+k)*v*sp.conjugate(v)-(a*V-W+B1)*u*sp.conjugate(u)
         -2*B0*sp.re(J*v*sp.conjugate(u)),"deformed radial current")
    w,a=sp.symbols("w a",positive=True)
    e=a*(1+a*a)
    phase=(a+e)*sp.log(w)+e*(1-w)
    path=w*sp.exp(I*phase)
    zero(D(path,w)-sp.exp(I*phase)*(1+I*(a+e*(1-w))),"spiral")
    for j in (1,2):
        zero(sp.re((a+I)*D(path,w,j).subs(w,1)),"double contact")
    print("PASS RN angular barrier recurrence and complex radial current")


if __name__ == "__main__":
    sphere()
    homogeneous()
    rotation()
    recurrence()
    print("PASS",checks,"symbolic identities")
