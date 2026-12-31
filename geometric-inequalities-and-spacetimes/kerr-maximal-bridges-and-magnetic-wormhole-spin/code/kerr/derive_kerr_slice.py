"""Exact identities for four-dimensional Ricci-flat Kerr. No numerical fitting."""
import sympy as s
from functools import lru_cache

x, r, a, q, p, h, t, d, w = s.symbols('x r a q p h t d w', real=True)
P = 1-x*x
S = r*r+q*x*x
D = 2*r-r*r-q
Q = D-P*p*p
R = s.Rational


def zero(expr):
    assert s.cancel(expr) == 0, expr


def metric():
    # Coordinates (advanced time, radius, cos(theta), ingoing azimuth)
    A = r*r+a*a
    Z = r*r+a*a*x*x
    g = s.Matrix([[2*r/Z-1,1,0,-2*a*r*P/Z],
                  [1,0,0,-a*P],[0,0,Z/P,0],
                  [-2*a*r*P/Z,-a*P,0,P*(A+2*r*a*a*P/Z)]])
    inv = s.Matrix([[a*a*P,A,0,a],[A,A-2*r,0,a],
                    [0,0,P,0],[a,a,0,1/P]])/Z
    return g,inv


def ricci():
    g,inv = metric()
    coords = [s.Symbol('v'),r,x,s.Symbol('psi')]
    idx = range(4)

    @lru_cache(None)
    def gamma(i,j,k):
        return s.cancel(sum(inv[i,l]*(g[l,k].diff(coords[j])+g[l,j].diff(coords[k])
                                       -g[j,k].diff(coords[l])) for l in idx)/2)
    for i in idx:
        for j in range(i,4):
            value = sum(gamma(k,i,j).diff(coords[k])-gamma(k,i,k).diff(coords[j])
                        +sum(gamma(k,i,j)*gamma(l,k,l)-gamma(k,i,l)*gamma(l,j,k)
                             for l in idx) for k in idx)
            zero(s.together(value).as_numer_denom()[0])


def geometry():
    g,inv = metric()
    Z = r*r+a*a*x*x
    A = r*r+a*a
    Delta = A-2*r
    for v in g*inv-s.eye(4):
        zero(v)
    zero(g.det()+Z**2)
    u,v = s.symbols('f_r f_x')
    H = 2*A*u-Delta*u*u-P*v*v-a*a*P
    E = s.Matrix([[u,v,0],[1,0,0],[0,1,0],[0,0,1]])
    zero((E.T*g*E).det()-Z*H)
    L = s.sqrt(Z*H)
    for z,b in [(u,A-Delta*u),(v,-P*v)]:
        zero(L.diff(z)*L-Z*b)
    zero(s.det(s.hessian(L,(u,v)))*H**2-Z*P*(A*A-Delta*a*a*P))
    # BL pullback to r(t,x), retaining the time derivative
    J = s.eye(4)
    J[0,1],J[3,1] = A/Delta,a/Delta
    bl = (J.T*g*J).applyfunc(s.cancel)
    E = s.Matrix([[1,0,0],[u,p,0],[0,1,0],[0,0,1]])
    zero((E.T*bl*E).det()-Z*(-Delta-P*p*p+(A*A-Delta*a*a*P)*u*u/Delta))
    # Ingoing radial graph
    zero((E.T*g*E).det()-Z*(-Delta-P*p*p+2*A*u-a*a*P*u*u))
    # Pole and equator regularity of any smooth polynomial in t
    theta = s.symbols('theta')
    f = s.Function('f')(s.cos(2*theta))
    for angle in [0,s.pi/2,s.pi]:
        assert f.diff(theta).subs(theta,angle)==0


def residual():
    L = s.sqrt(S*Q)
    def total(z):
        return z.diff(x)+p*z.diff(r)+h*z.diff(p)
    # L_r - d_x L_p = sqrt(S/Q) F / (S Q)
    F = Q*(S*(P*h-2*x*p+1-r)+r*D+q*x*P*p) - S*P*p*total(Q)/2
    Z = S*Q
    for var in (r,p):
        zero(2*L*L.diff(var)-Z.diff(var))
    zero((Z.diff(r)-total(Z.diff(p)))*Q/2+Z.diff(p)*total(Z)/(4*S)-F)
    zero(F.subs({r:R(3,2),q:0,h:0,p:0}))
    zero(L.subs({r:R(3,2),q:0,p:0})*4-3*s.sqrt(3))
    return F


def scaled():
    H = 4*(1-t*t)
    z = 1+d*w
    Z = z*z+(1-d)*(1+t)/2
    B = 1-d*w*w
    C = B-d*H*p*p
    L = H*h-(2+6*t)*p-w
    I = Z*L+z*B+(1-d)*H*p/4
    K = w-4*t*p+H*h
    F = C*I + Z*d*H*p*p*K
    transformed = residual().subs({r:z,q:1-d,p:4*x*d*p,h:d*(4*p+16*x*x*h)}, simultaneous=True)
    zero(transformed-d**2*F.subs(t,2*x*x-1))
    for var,expr in [
        (w,-2*d*w*I+C*(2*d*z*L-Z+d*B-2*d*z*w)+d*H*p*p*(2*d*z*K+Z)),
        (p,-2*d*H*p*I+C*(-Z*(2+6*t)+(1-d)*H/4)+Z*d*H*(2*p*K-4*t*p*p)),
        (h,Z*H*B)]:
        zero(F.diff(var)-expr)
    zero(F.subs(d,0)-((3+t)*L/2+1+H*p/4))
    A = s.sqrt(Z*C)
    zero(A.subs(d,0)**2-(3+t)/2)
    zero((A.diff(d)*2*A).subs(d,0)-(2*w-(1+t)/2-(3+t)*(w*w+H*p*p)/2))
    zero(s.integrate(s.sqrt(1+x*x),(x,0,1))*2-s.sqrt(2)-s.asinh(1))
    zero(2*s.sqrt(S*Q)*s.sqrt(S*Q).diff(q)-(Q*x*x-S))
    return F


def series(n=5):
    """Truncated SymPy polynomial arithmetic over QQ[x,q]."""
    F = s.Poly(residual(),r,p,h,q,x)
    def pol(z):
        return s.Poly(z,q,x,domain=s.QQ)
    def trunc(z):
        return s.Poly.from_dict({k:v for k,v in z.terms() if k[0]<=n},(q,x),domain=s.QQ)
    def subst(U):
        args = [U,U.diff(x),U.diff(x).diff(x),pol(q),pol(x)]
        powers = [[pol(1)] for _ in args]
        for j,z in enumerate(args):
            for _ in range(F.degree(j)):
                powers[j].append(trunc(powers[j][-1]*z))
        out = pol(0)
        for indices,c in F.terms():
            term = pol(c)
            for arr,i in zip(powers,indices):
                if i:
                    term = trunc(term*arr[i])
            out += term
        return out.as_expr()
    U = pol(R(3,2))
    for k in range(1,n+1):
        forcing = subst(U).coeff(q,k)
        # Linearization = 27/16 (Delta_S2 - 2)
        b = s.symbols('b:'+str(k+1))
        Y = sum(b[j]*x**(2*j) for j in range(k+1))
        eq = forcing+R(27,16)*((P*Y.diff(x)).diff(x)-2*Y)
        sol, = s.linsolve(s.Poly(eq,x).all_coeffs(),b)
        U += pol(Y.subs(dict(zip(b,sol)))*q**k)
    assert subst(U)==0
    z = U.as_expr()
    zero(z.coeff(q,1)+(13+x*x)/36)
    norm2 = trunc((U**2+pol(q*x*x))*(2*U-U**2-pol(q)-pol(P)*U.diff(x)**2)*R(16,27))
    root = pol(1)
    for k in range(1,n+1):
        root += pol((norm2-root**2).as_expr().coeff(q,k)*q**k/2)
    assert trunc(root**2)==norm2
    rate = s.integrate(root.as_expr(),(x,0,1))
    zero(rate.coeff(q,1)+R(16,27))
    return [z.coeff(q,i) for i in range(n+1)], [rate.coeff(q,i) for i in range(n+1)]


def shape_checks():
    # r=1+e sin y, b=cos y, z=sin y, c=cos theta, u=sin theta
    e,b,z,c,u,v,m = s.symbols('e b z c u v m')
    j = 1-e*e
    R0 = 1+e*z
    Z = R0**2+j*c*c
    def dy(f):
        return b*f.diff(z)-z*f.diff(b)
    def dt(f):
        return c*f.diff(u)-u*f.diff(c)
    A = -z/b+e*b*R0/Z
    B = c/u-j*u*c/Z
    # logarithmic derivatives of the weight
    G2 = u*u*b*b*Z
    zero(dy(G2)-2*A*G2)
    zero(dt(G2)-2*B*G2)
    # EL after dividing by weight/sqrt(1-v^2)
    zero(A*(1-v*v)+(B+v*A)*v+m+v*v*m/(1-v*v)-(A+B*v+m/(1-v*v)))
    zero(dy(A)+(z*z+b*b)/b**2+e*z*R0/Z+e*e*b*b*(R0**2-j*c*c)/Z**2)
    zero(dy(B)-2*j*u*c*R0*e*b/Z**2)
    zero(dt(A)-dy(B))
    zero(dt(B)+(u*u+c*c)/u**2+j*(c*c-u*u)/Z+2*(j*u*c/Z)**2)
    zero(A.diff(e)-b*(R0**2+j*c*c*(R0+e*z)+2*e**2*R0*c*c)/Z**2)
    zero(B.diff(e)-2*u*c*(e*R0**2+j*R0*z)/Z**2)
    # Schur complement of Hessian of the original density, multiplied by Q/L
    y = r-1
    B0 = d-y*y
    Q0 = B0-p*p
    L = s.sqrt(S*Q0)
    rr,rp,pp = [s.factor(s.cancel(L.diff(i,k)*Q0/L)) for i,k in ((r,r),(r,p),(p,p))]
    zero(pp+B0/Q0)
    zero(rr-rp**2/pp-(Q0*q*x*x/S**2-1+p*p*Q0*r*r/(B0*S**2)
                         -2*r*y*Q0/(S*B0)-y*y/B0))


def horizon():
    g,inv = metric()
    # R=1+sqrt(1-a^2). Reduce polynomials modulo a^2=2R-R^2.
    rh = s.Symbol('R')
    A = 2*rh
    Z = rh*rh+a*a*x*x
    kap = (rh-1)/A
    chi = s.Matrix([1,0,0,a/A])
    n = s.Matrix([-1,a*a*P/(2*A),0,0])
    N = inv*n
    def on_horizon(expr):
        num = s.together(expr.subs(r,rh)).as_numer_denom()[0]
        zero(s.rem(num,a*a+rh*rh-2*rh,a))
    on_horizon((n.T*N)[0])
    on_horizon((n.T*chi)[0]+1)
    on_horizon(N[1]+A/Z)
    on_horizon((chi.T*g*chi)[0].diff(r)+2*kap*(g*chi)[1])
    gamma = g[2:,2:]
    on_horizon(gamma.det()-A**2)
    theta = -A/Z*(4*rh*A-2*(rh-1)*a*a*P)/(2*A*A)
    on_horizon(N[1]*gamma.det().diff(r)/(2*gamma.det())-theta)
    one = g*chi
    coords = [s.Symbol('v'),r,x,s.Symbol('psi')]
    for i,expected in [(2,a*a*x/Z),(3,-A*one[3].diff(r)/(2*Z))]:
        omega = -sum(N[l]*(one[l].diff(coords[i])-one[i].diff(coords[l])) for l in range(4))/2
        on_horizon(omega-expected)
    zero((P/Z).diff(x)+2*a*a*x/Z*P/Z-P.diff(x)/Z)
    zero((kap*theta).subs({a:0,rh:2})+R(1,4))
    # Frame (k,N,e1,e2), with orthonormal screen at a point
    def dot(X,Y):
        return -X[0]*Y[1]-X[1]*Y[0]+X[2]*Y[2]+X[3]*Y[3]
    b,c = s.symbols('alpha_1 alpha_2')
    NN = [(b*b+c*c)/2,1,b,c]
    zero(dot(NN,NN))
    for Y in ([b,0,1,0],[c,0,0,1]):
        zero(dot(NN,Y))
    Cab,om1,om2,Hess = s.symbols('Cab omega_1 omega_2 Hess')
    zero(-dot(NN,[Cab+om1*c+om2*b+Hess,0,0,0])-Cab-om1*c-om2*b-Hess)


def response():
    # At a point in an orthonormal tangent frame
    u = s.symbols('u')
    H = s.Matrix(3,3,s.symbols('h:9'))
    zero(((s.eye(3)+u*H).det()).diff(u).subs(u,0)-s.trace(H))
    M,J = s.symbols('M J',positive=True)
    F = s.Function('F')
    z = J**2/M**4
    V = M**2*F(z)
    zero(V.diff(M)-2*M*(F(z)-2*z*s.diff(F(q),q).subs(q,z)))
    zero(V.diff(J)-2*J/M**2*s.diff(F(q),q).subs(q,z))
    # Time flux of the BL radial graph and both signs of the cap norm
    A = r*r+q
    B = A*A+D*q*P
    H0 = D-P*p*p-B*u*u/D
    L = s.sqrt(S*H0)
    zero((L-u*L.diff(u))*L-S*Q)
    for b in (R(1,2),-R(1,2)):
        zero((D**2*(A/D+b)**2-B)/D-(2*A*b+D*b*b-q*P))
    # Angular front velocity in the conditional level-set model
    beta,kap,threshold = s.symbols('beta kappa threshold',positive=True)
    time = s.log(threshold/beta)/kap
    zero(time.diff(beta)+1/(kap*beta))


def identities():
    # The graph current equals sqrt(-g) times the unit normal up to orientation.
    g,inv = metric()
    u,v = s.symbols('u v')
    normal = s.Matrix([1,-u,-v,0])
    Z = r*r+a*a*x*x
    A = r*r+a*a
    zero((normal.T*inv*normal)[0]*Z+2*A*u-(A-2*r)*u*u-P*v*v-a*a*P)
    zero(Z*(inv*normal)[1]-A+(A-2*r)*u)
    zero(Z*(inv*normal)[2]+P*v)
    # First variation at Schwarzschild
    F = residual()
    for arg,der in [(r,-2),(p,-2*x),(h,P)]:
        zero(F.diff(arg).subs({r:R(3,2),p:0,h:0,q:0})-R(27,16)*der)
    # Limiting divergence operator and integration-by-parts identity
    S0 = s.sqrt(1+x*x)
    def dx(f):
        return f.diff(x)+p*f.diff(w)+h*f.diff(p)
    eq = dx(P*S0*p)-S0*w+1/S0
    zero(S0*eq-((1+x*x)*(P*h-2*x*p-w)+1+x*P*p))
    zero(w*eq-dx(P*S0*w*p)+S0*(w*w+P*p*p)-w/S0)
    # Constant-radius benchmark primitive
    spin,rad = s.symbols('spin rad',positive=True)
    primitive = (x*s.sqrt(rad**2+spin**2*x**2)+rad**2*s.asinh(spin*x/rad)/spin)/2
    zero(s.simplify(primitive.diff(x)-s.sqrt(rad**2+spin**2*x**2)))
    # Exact factor converting (5) to (3) after changing radial variable
    e,C,B,Z0 = s.symbols('e C B Z0',positive=True)
    zero(e*s.sqrt(B)*e**4/(s.sqrt(Z0*e**2*C)*e**2*C)
         / (e*s.sqrt(B*Z0)/s.sqrt(C/B))-e/(Z0*C*s.sqrt(B)))


def check():
    identities()
    shape_checks()
    horizon()
    response()
    geometry()
    ricci()
    scaled()
    return series()


if __name__ == '__main__':
    for k,(profile,rate) in enumerate(zip(*check())):
        print(k,s.factor(profile),rate)
