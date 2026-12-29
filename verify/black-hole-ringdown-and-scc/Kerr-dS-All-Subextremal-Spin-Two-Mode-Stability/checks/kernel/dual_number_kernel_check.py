#!/usr/bin/env python3
"""Exact 4D stationary calculation over Q(r,p,...)[eps]/eps².

Run python3 -B dual_number_kernel_check.py with python-flint (tested 0.9.0).
No input files, numerical substitutions or calls to upstream geometry routines.
Hypotheses for the calculation are the ordinary orthogonally transitive chart,
independent signed eigenvalues and adapted commuting Killing generators as
in the stationary calculation.  The unadjusted triple is conformal Killing-Yano.
The closed equation is imposed after removing the phase and the acceleration.
The latter is put back in the FULL connection and curvature calculation.
All variables range formally.  h = Lambda/3 and p is the angular eigenvalue.
"""
import sys
if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python (-O or -OO)")

from functools import cache
from itertools import combinations, permutations, product
import flint
from flint import fmpq_mpoly_ctx

flint.ctx.threads = 1
names = ("r p q qr qrr P Pp Ppp u ur urr v vp vpp up vr "
         "h M a n b dM da dn de dc z0 z1 z2 z3 U V k m").split()
ring = fmpq_mpoly_ctx.get(tuple(names))
gens = ring.gens()
poly = dict(zip(names, gens))
one = ring.constant(1)
zero = ring.constant(0)


class Ratio:
    """Fractions of exact multivariate polynomials. Zero iff numerator vanishes."""
    __slots__ = ("num", "den")

    def __init__(self, x, y=one):
        if not y:
            raise ZeroDivisionError("non-unit denominator")
        if not x:
            self.num, self.den = zero, one
            return
        if not y.is_one():
            if not y.is_constant():
                g = x.gcd(y)
                if not g.is_one():
                    x, y = x // g, y // g
            c = y.leading_coefficient()
            x, y = x/c, y/c
        self.num, self.den = x, y

    def __add__(self, other):
        if not self.num:
            return other
        if not other.num:
            return self
        if self.den == other.den:
            return Ratio(self.num+other.num, self.den)
        return Ratio(self.num*other.den + self.den*other.num, self.den*other.den)

    def __neg__(self):
        return Ratio(-self.num, self.den)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return Ratio(self.num*other.num, self.den*other.den)

    def __truediv__(self, other):
        return Ratio(self.num*other.den, self.den*other.num)

    def diff(self, op):
        def run(x):
            return sum((x.derivative(i)*c for i,c in op), zero)
        return Ratio(run(self.num)*self.den - self.num*run(self.den), self.den**2)

    def put(self, images):
        if not self.num:
            return self
        return Ratio(self.num.compose(*images), self.den.compose(*images))

    def __repr__(self):
        return f"({self.num})/({self.den})"


def rat(x):
    if isinstance(x, Ratio):
        return x
    return Ratio(ring.constant(x) if isinstance(x, int) else x)


class D:
    __slots__ = ("base", "dot")

    def __init__(self, x=0, dx=0):
        self.base, self.dot = rat(x), rat(dx)

    def __add__(self, other):
        y = dual(other)
        return D(self.base+y.base, self.dot+y.dot)

    __radd__ = __add__

    def __neg__(self):
        return D(-self.base, -self.dot)

    def __sub__(self, other):
        return self + (-dual(other))

    def __rsub__(self, other):
        return dual(other) + (-self)

    def __mul__(self, other):
        y = dual(other)
        return D(self.base*y.base, self.base*y.dot + self.dot*y.base)

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = dual(other)
        t = self.base/y.base
        return D(t, (self.dot-t*y.dot)/y.base)

    def __rtruediv__(self, other):
        return dual(other)/self

    def __pow__(self, n):
        if n < 0:
            return 1/(self**(-n))
        ans = D(1)
        for _ in range(n):
            ans = ans*self
        return ans

    def diff(self, op):
        return D(self.base.diff(op), self.dot.diff(op))

    def put(self, images):
        return D(self.base.put(images), self.dot.put(images))

    def __repr__(self):
        return f"{self.base} + eps*{self.dot}"


def dual(x):
    return x if isinstance(x, D) else D(x)


def symbols(s):
    return tuple(D(poly[t]) for t in s.split())


def as_poly(x):
    x = dual(x)
    if x.dot.num or not x.base.den.is_one():
        raise ValueError(f"expected polynomial, got {x}")
    return x.base.num


def substitution(**kw):
    if not set(kw) <= set(names):
        raise KeyError(set(kw)-set(names))
    return tuple(as_poly(kw[i]) if i in kw else poly[i] for i in names)


def partial(x, var):
    return dual(x).diff(((names.index(var), one),))


def check(res, *label):
    res = dual(res)
    if res.base.num or res.dot.num:
        raise ArithmeticError(f"{label} residual {repr(res)[:400]}")


def passed(*items):
    print("PASS", *items, flush=True)


r,p,h,M,a,n,b,dM,da,dn = symbols("r p h M a n b dM da dn")
q,qr,qrr,P,Pp,Ppp,u,ur,urr,v,vp,vpp,up,vr = symbols("q qr qrr P Pp Ppp u ur urr v vp vpp up vr")
eps = D(0,1)
Qj, Pj = q+eps*u, P+eps*v
S = r*r+p*p
X = 1+h*a*a
I = range(4)
pairs = tuple(combinations(I, 2))


def sign(t):
    if len(set(t)) < len(t):
        return 0
    return (-1)**sum(t[i] > t[j] for i,j in pairs)


def wedge(U,V,i,j):
    return U[i]*V[j]-U[j]*V[i]


def principal_planes():
    # Project the *general* closed equation, before assuming Carter form.
    # In a local Lorentz frame H=-r e01 + p e23. The projections of
    # derivatives of the normalized, mutually dual planes onto either
    # area form vanish. xi = z, K xi = zeta, K=(*H)^sharp squared.
    eta = (-1,1,1,1)
    z = symbols("z0 z1 z2 z3")
    def rhs(i,j,k):
        return eta[i]*((i==j)*eta[k]*z[k]-(i==k)*eta[j]*z[j])
    dr = [-rhs(i,0,1) for i in I]
    dp = [rhs(i,2,3) for i in I]
    def pairing(x,y):
        return sum(eta[i]*x[i]*y[i] for i in I)
    A,B = pairing(dr,dr),pairing(dp,dp)
    zl = [eta[i]*z[i] for i in I]
    tr = [-zl[0]/A,-zl[1]/A,0,0]
    zp = [0,0,zl[2]/B,zl[3]/B]
    F = [[p*((i,j)==(0,1))-p*((i,j)==(1,0))
          +r*((i,j)==(2,3))-r*((i,j)==(3,2)) for j in I] for i in I]
    zz = [sum(eta[i]*F[i][j]*eta[j]*F[j][k]*z[k] for j,k in product(I,repeat=2))
          for i in I]
    coframe = (dr,dp,tr,zp)
    for i,alpha in enumerate(coframe):
        check(sum(alpha[k]*z[k] for k in I)-(0,0,1,1)[i], "xi", i)
        check(sum(alpha[k]*zz[k] for k in I)-(0,0,p*p,-r*r)[i],"K xi",i)
        for j,beta in enumerate(coframe):
            check(pairing(alpha,beta)-(i==j)*(A,B,-1/A,1/B)[i],"Gram",i,j)
    for i,j in pairs:
        check(wedge(dr,tr,i,j)-int((i,j)==(0,1)), "area E")
        check(wedge(dp,zp,i,j)-int((i,j)==(2,3)), "area D")
    # Thus in OT coordinates the last two covectors are T and Z below:
    # they annihilate the base and their two orbit evaluations are fixed.
    # The six free symmetric OT entries have only A=Q/S, B=P/S left.
    passed("general CKY projection, K xi, 16 inverse Gram entries, both plane forms")


# Noncoordinate coframe dr, dp, T=dτ+p²dψ, Z=dτ-r²dψ. Its vectors
# differentiate invariant scalars by d/dr, d/dp, 0, 0 respectively.
co = ((1,0,0,0),(0,1,0,0),(0,0,1,p*p),(0,0,1,-r*r))
frame = ((1,0,0,0),(0,1,0,0),(0,0,r*r/S,1/S),(0,0,p*p/S,-1/S))
E = [[int(i==0 and j==2)-int(i==2 and j==0) for j in I] for i in I]
B = [[int(i==1 and j==3)-int(i==3 and j==1) for j in I] for i in I]


@cache
def structure(i,j,k):
    # theta^k([e_i,e_j]) in the coordinate basis (r,p,tau,psi).
    def act(i,j,l):
        return sum(frame[i][t]*partial(frame[j][l],names[t]) for t in (0,1))
    return sum(co[k][l]*(act(i,j,l)-act(j,i,l)) for l in I)


def derivation(terms):
    return tuple((names.index(k),as_poly(x)) for k,x in terms.items())


separated = (
    derivation(dict(r=1,q=qr,qr=qrr,u=ur,ur=urr)),
    derivation(dict(p=1,P=Pp,Pp=Ppp,v=vp,vp=vpp)))
mixed = (separated[0]+derivation(dict(v=vr)), separated[1]+derivation(dict(u=up)))


class Geometry:
    def __init__(self, general):
        # Before separation the 1-jet of each perturbation is unrestricted.
        # Later b is an independent conformal perturbation.
        self.ops = mixed if general else separated
        self.W = D(1) if general else 1+eps*b*r*p
        self.g = tuple(self.W**2*z for z in (S/Qj,S/Pj,-Qj/S,Pj/S))
        self.H = [[self.W**3*(-r*E[i][j]+p*B[i][j]) for j in I] for i in I]
        self.F = [[self.W**3*(p*E[i][j]+r*B[i][j]) for j in I] for i in I]

    def d(self,i,x):
        return x.diff(self.ops[i]) if i<2 else D()

    def metric(self,i,j):
        return self.g[i] if i==j else D()

    @cache
    def gamma(self,k,i,j):
        # Koszul formula: nabla_{e_i} e_j = Gamma^k_ij e_k
        g = self.g
        return (self.d(i,self.metric(j,k))+self.d(j,self.metric(k,i))
                -self.d(k,self.metric(i,j))+structure(i,j,k)*g[k]
                -structure(j,k,i)*g[i]+structure(k,i,j)*g[j])/(2*g[k])

    def connection(self):
        for i,j,k in product(I,repeat=3):
            check(self.gamma(k,i,j)-self.gamma(k,j,i)-structure(i,j,k),"torsion",i,j,k)
            check(self.d(i,self.metric(j,k))-self.g[k]*self.gamma(k,i,j)
                  -self.g[j]*self.gamma(j,i,k),"metricity",i,j,k)

    @cache
    def nabla(self,which,i,j,k):
        f = getattr(self,which)
        return self.d(i,f[j][k])-sum(self.gamma(t,i,j)*f[t][k]+
                                      self.gamma(t,i,k)*f[j][t] for t in I)

    def closed_residual(self,i,j,k):
        return (self.nabla("H",i,j,k)-self.metric(i,j)*self.metric(k,2)
                -self.metric(i,j)*self.metric(k,3)+self.metric(i,k)*self.metric(j,2)
                +self.metric(i,k)*self.metric(j,3))

    def check_cky(self):
        # Coordinate volume W⁴ S dr^dp^dτ^dψ is minus W⁴ times
        # the ordered coframe wedge.
        for i,j in pairs:
            star = -self.W**4*sum(sign((i,j,k,l))*self.H[k][l]/(self.g[k]*self.g[l])
                                 for k,l in pairs)
            check(star-self.F[i][j],"Hodge",i,j)
        currents = []
        for field in ("H","F"):
            cov = [sum(self.nabla(field,i,i,k)/self.g[i] for i in I)/3 for k in I]
            currents.append([cov[i]/self.g[i] for i in I])
            for i,(j,k) in product(I,pairs):
                alt = sum(self.nabla(field,x,y,z) for x,y,z in ((i,j,k),(j,k,i),(k,i,j)))
                check(self.nabla(field,i,j,k)-alt/3-self.metric(i,j)*cov[k]
                      +self.metric(i,k)*cov[j],"CKY",field,i,j,k)
        for i in I:
            check(currents[1][i]+eps*b*(0,0,p*p,-r*r)[i],"J",i)
        # Direct closure obstruction. It cannot be imposed on the restored
        # real form when b != 0, even at p=0 since r>0.
        for i,j,k in combinations(I,3):
            dh = sum(self.nabla("H",x,y,z) for x,y,z in ((i,j,k),(j,k,i),(k,i,j)))
            target = {(0,1,2): r*r, (0,1,3): p*p}.get((i,j,k),0)
            check(dh-3*eps*b*target,"dH",i,j,k)
        return currents

    @cache
    def riemann(self,a,t,i,j):
        # R^a_{t i j}, with the bracket correction in a moving frame.
        if i==j:
            return D()
        if i>j:
            return -self.riemann(a,t,j,i)
        G = self.gamma
        return (self.d(i,G(a,j,t))-self.d(j,G(a,i,t))+
                sum(G(a,i,k)*G(k,j,t)-G(a,j,k)*G(k,i,t)
                    -structure(i,j,k)*G(a,k,t) for k in I))

    def ric(self,i,j):
        return sum(self.riemann(t,i,t,j) for t in I)


def separation():
    for i,j in product(I,repeat=2):
        check(sum(co[i][k]*frame[j][k] for k in I)-int(i==j), "dual frame",i,j)
    G = Geometry(True)
    G.connection()
    # These are actual 4D connection rows. Both pivots are units for r>0,
    # Q != 0, S>0. There is no division by p or by g(xi,xi).
    check(G.closed_residual(0,1,2)+eps*r*up/(2*q), "Q_p pivot")
    check(G.closed_residual(3,2,3)-eps*r*q*vr/(2*S**2), "P_r pivot")
    sep = substitution(up=0,vr=0)
    for i,(j,k) in product(I,pairs):
        check(G.closed_residual(i,j,k).put(sep),"closed CKY after separation",i,j,k)
    passed("24 closed CKY rows iff Q_p=P_r=0, pivots -r/(2q), r*q/(2S²)")


def ricci_reduction(G):
    no_b = substitution(b=0)
    C = (r*(qr+eps*ur)-p*(Pp+eps*vp)-Qj+Pj)/S**2
    Rq = -(qrr+eps*urr)/(2*S)+C
    Rp = -(Ppp+eps*vpp)/(2*S)-C
    for i,j in product(I,repeat=2):
        check((G.ric(i,j)-(Rq,Rp,Rq,Rp)[i]*G.metric(i,j)).put(no_b),
              "off-shell Ricci",i,j)
    check(2*(Rq+Rp)-12*h+(qrr+Ppp+eps*(urr+vpp)+12*h*S)/S,"trace")
    # Vanishing trace defect gives Q'''=-24hr, P'''=-24hp on differentiating
    # in the two independent variables. Exhibit the complete first integrals.
    def integrate(t,f,df,ddf,axis):
        e = ddf/2+6*h*t*t
        L = df-t*ddf-8*h*t**3
        c = f-t*df+t*t*ddf/2+3*h*t**4
        op = separated[axis]+derivation({"qrr" if axis==0 else "Ppp":-24*h*t})
        for v0 in (e,L,c):
            check(v0.diff(op),"constant of integration",axis)
        check(f-(-h*t**4+e*t*t+L*t+c),"reconstruction",axis)
        return e,L,c
    eq,Lq,cq = integrate(r,Qj,qr+eps*ur,qrr+eps*urr,0)
    ep,Lp,cp = integrate(p,Pj,Pp+eps*vp,Ppp+eps*vpp,1)
    check(eq+ep-(qrr+Ppp+eps*(urr+vpp)+12*h*S)/2,"common e")
    check((Rq-3*h)*S*S+(eq+ep)*p*p-cp+cq, "common c, radial")
    check((Rp-3*h)*S*S+(eq+ep)*r*r+cp-cq, "common c, angular")
    # Orbit/base rescaling is a gauge. Check the coframe factors and all
    # diagonal coefficients for k r, k p, tau/k, psi/k³ and k⁴(Q,P).
    k, = symbols("k")
    for t in (r,p):
        check((k*t)**2/k**3-t**2/k,"T and Z rescaling")
    for f in (Qj,Pj):
        check((k*k*S)/(k**4*f)*k*k-S/f,"base rescaling")
        check((k**4*f)/(k*k*S)/k**2-f/S,"orbit rescaling")
    check(partial(k**2*(1-h*a*a)+h*k**4*a*a,"k").put(substitution(k=1))-2*X,
          "scale normalization")
    # No restriction on the four surviving integration constants. The
    # arbitrary constants of the linear terms are named -2 M and +2 n.
    # Solve the gauge explicitly and check the two normalized polynomials.
    de,dc = symbols("de dc")
    e,c = 1-h*a*a+eps*de, a*a+eps*dc
    scale = -(de+h*dc)/(2*X)
    k1 = 1+eps*scale
    aa = a+eps*(dc+4*a*a*scale)/(2*a)
    mass = M+eps*(dM+3*M*scale)
    check(k1**2*e+h*k1**4*c-1,"normalized e+h c")
    check(aa**2-k1**4*c,"spin coordinate")
    f,g = r/k1,p/k1
    Qs = k1**4*(-h*f**4+e*f**2-2*(M+eps*dM)*f+c)
    Ps = k1**4*(-h*g**4-e*g**2+2*eps*dn*g+c)
    check(Qs-(r*r+aa*aa)*(1-h*r*r)+2*mass*r,"normalized Q")
    check(Ps-(aa*aa-p*p)*(1+h*p*p)-2*eps*dn*p,"normalized P")
    passed("16 off-shell dual Ricci rows, trace, six first integrals, matching constants, scale derivative 2X")



def restored(G):
    # Finite n in the base quartics is deliberate. It checks the b*n
    # acceleration correction even though the Kerr tangent has n0=0.
    Ma, aa, na = M+eps*dM, a+eps*da, n+eps*dn
    q4 = (r*r+aa*aa)*(1-h*r*r)-2*Ma*r-2*eps*b*n*r**3
    p4 = (aa*aa-p*p)*(1+h*p*p)+2*na*p+2*eps*b*M*p**3
    jets = {}
    for var,x0,ij in (("r",q4,(("q","u"),("qr","ur"),("qrr","urr"))),
                      ("p",p4,(("P","v"),("Pp","vp"),("Ppp","vpp")))):
        for t,dt in ij:
            jets[t],jets[dt] = D(x0.base),D(x0.dot)
            x0 = partial(x0,var)
    on_shell = substitution(**jets)
    for i,j in product(I,repeat=2):
        check((G.ric(i,j)-3*h*G.metric(i,j)).put(on_shell),"PD Einstein",i,j)
    passed("16 PD Einstein rows at finite n including b*n, dM, da, dn")
    # Real Riemann identity, testing the real and imaginary Weyl parts
    # through all pair components.  E and B here have unit weight before
    # multiplying each area form by W².
    C,T = r*(r*r-3*p*p),p*(3*r*r-p*p)
    check(C*C+T*T-S**3, "complex norm")
    check(C-(r**3-3*r*p*p),"Re (r+i p)^3")
    check(T-(3*r*r*p-p**3),"Im (r+i p)^3")
    wr = -(Ma*C+na*T)/(S**3*G.W**3)
    wi = -(Ma*T-na*C)/(S**3*G.W**3)
    for (i,j),(k,l) in product(pairs,repeat=2):
        gg = G.metric(i,k)*G.metric(j,l)-G.metric(i,l)*G.metric(j,k)
        cr = 3*G.W**4*(E[i][j]*E[k][l]-B[i][j]*B[k][l])+gg
        ci = -G.W**4*(sign((i,j,k,l))+3*(B[i][j]*E[k][l]+E[i][j]*B[k][l]))
        res = G.g[i]*G.riemann(i,j,k,l)-h*gg-wr*cr+wi*ci
        check(res.put(on_shell),"Weyl",i,j,k,l)
    passed("36 real Riemann pair rows, w=-(M-i n)(1-eps b r p)^3/(r-i p)^3 with varied M,n")



def independence(currents):
    # At Kerr, the intrinsic Weyl normalization with fixed numerator M
    # multiplies H+i F by alpha+i beta, whose cube times (M_eps-i eps dn)
    # must equal M. No metric gauge can vary the zero background J.
    alpha,beta = 1-eps*dM/(3*M),eps*dn/(3*M)
    C,T = alpha**3-3*alpha*beta**2, 3*alpha**2*beta-beta**3
    check(C*(M+eps*dM)+T*eps*dn-M, "phase real")
    check(T*(M+eps*dM)-C*eps*dn, "phase imaginary")
    xi,J = currents
    for i in I:
        intrinsic = alpha*J[i]+beta*xi[i]
        check(intrinsic-eps*(dn*(0,0,1,1)[i]/(3*M)-b*(0,0,p*p,-r*r)[i]),
              "gauge invariant J",i)
    # With dn=b=0, m is the positive real cube root of M.  The invariant
    # identity holds as a polynomial in R on every radial interval.
    m, = symbols("m")
    R,Y = r/m,p/m
    A0,B0 = (1-h*a*a)/m**2,a*a/m**4
    Q0 = (r*r+a*a)*(1-h*r*r)-2*m**3*r
    scalar = (R*R+Y*Y)*(Q0/S)/m**2+h*R**4+2*R
    check(scalar-A0*R**2-B0,"I identity")
    det = (partial(A0,"m")*partial(B0,"a")-partial(A0,"a")*partial(B0,"m"))/(3*m*m)
    check(det+4*a*X/(3*m**9),"mass,spin Jacobian")
    passed("intrinsic J'=(dn/3M) d/dtau - b d/dpsi, Jacobian -4aX/(3M³), four local directions")


def axes():
    # Simultaneous Kerr tangents. Here n denotes the first-order NUT
    # coefficient (dn in the finite-background calculation).
    U,V = symbols("U V")
    aa, MM = a+eps*da,M+eps*dM
    XX = 1+h*aa**2
    P4 = (aa*aa-p*p)*(1+h*p*p)+eps*(2*n*p+2*b*M*p**3)
    Q4 = (aa*aa+r*r)*(1-h*r*r)-2*MM*r
    W2 = (1+eps*b*r*p)**2
    B0 = 1/(a*X)
    Bv = (1+eps*V)/(aa*XX)
    Av = -Bv*aa*aa+eps*U*B0
    d = (n+b*M*a*a)/X
    C = 2*n+6*b*M*a*a-(2+10*h*a*a)*d
    check(C-4*b*M*a*a+8*h*a*a*d,"odd slope")
    common,conical,squares = [],[],[]
    for s in (1,-1):
        rho = s*aa+eps*d
        squares.append(rho**2)
        def at(x):
            # Taylor substitution at p=rho over dual numbers, including
            # the derivative of the zeroth order term.
            return (x+eps*(s*da+d)*partial(x,"p")).put(substitution(p=s*a))
        check(at(P4),"root",s)
        slope = at(partial(P4,"p"))
        check(slope+2*s*aa*XX-eps*C,"raw signed slope",s)
        check((slope+2*s*aa*XX-4*eps*b*M*a*a).put(substitution(n=-b*M*a*a)),
              "post-axis slope",s)
        # One physical circle on both poles. U,V are the residual changes
        # of its coefficients after removing the regular spin contribution.
        R = (Av+Bv*rho**2)/B0
        T = (Bv*slope+2*s)/B0
        check(R-eps*(U+2*s*a*d),"axis row",s)
        check(T-eps*(C-2*s*a*X*V),"slope row",s)
        common.append(X*D(R.dot))
        conical.append(X*D(T.dot))
        # Impose g(V,.)=0 at this pole, i.e. Av=-Bv*rho². Compute f=g(V,V)
        # itself and its derivatives at the root before taking the quotient.
        f = W2*Bv**2*(P4*(rho*rho+r*r)**2-Q4*(p*p-rho*rho)**2)/S
        check(at(f),"f",s)
        check(at(partial(f,"r")),"f_r",s)
        fp = at(partial(f,"p"))
        check(fp-at(W2*S)*Bv**2*slope,"f_p",s)
        # Since f_r vanishes, its square contributes zero to the first
        # derivative of |df|². The other term uses g^pp=P/(W² S).
        gpp = P4/(W2*S)
        check(at(gpp),"inverse angular metric",s)
        numerator_prime = at(partial(gpp,"p"))*fp**2
        ratio = numerator_prime/(4*fp)
        check(ratio-(Bv*slope)**2/4,"elementary flatness",s)
    check(squares[0]-squares[1]-4*eps*a*d,"common-axis invariant")
    rows = common+conical
    cols = ("n","b","U","V")
    jac = [[partial(row,name) for name in cols] for row in rows]
    for row,coeff in zip(rows,jac):
        check(row-sum(c*t for c,t in zip(coeff,(n,b,U,V))),"linear system")
    det = D()
    for perm in permutations(I):
        term = D(sign(perm))
        for i,j in enumerate(perm):
            term *= jac[i][j]
        det += term
    check(det+64*M*a**4*X**4,"four axis rows scaled by X")
    passed("moving roots, signed slopes, two elementary-flatness limits, det = -64 M a^4 X^4")


def main():
    print(f"python-flint {flint.__version__}, threads={flint.ctx.threads}, exact dual fractions",flush=True)
    principal_planes()
    separation()
    G = Geometry(False)
    G.connection()
    currents = G.check_cky()
    passed("Hodge, 48 conformal CKY rows and J = -eps b d/dpsi")
    ricci_reduction(G)
    restored(G)
    independence(currents)
    axes()
    print("DUAL_NUMBER_KERNEL_CHECK PASS", flush=True)


if __name__ == "__main__":
    main()
