"""Exact checks of local geometric, semiclassical, sampler and countertest formulas."""
from fractions import Fraction as Q
from itertools import product
from random import Random

import sympy as sp

n = 0


def equal(expression, value=0):
    global n
    test = sp.factor(sp.cancel(expression - value))
    if test != 0:
        raise ArithmeticError(str(test))
    n += 1


def local_curvature():
    # Build algebraic curvature tensors by the Gauss formula in a Lorentz frame.
    # Check the less immediate quartic double trace on tensors with Weyl curvature.
    inds = range(4)
    eps = (-1, 1, 1, 1)
    rng = Random(20261229)
    for _ in range(5):
        data = []
        for j in range(3):
            h = [[rng.randrange(-9, 10) for _ in inds] for _ in inds]
            data.append([[h[i][q]+h[q][i] for q in inds] for i in inds])
        ri = {(i,a,j,b): sum(h[i][j]*h[a][b]-h[i][b]*h[a][j] for h in data)
              for i,a,j,b in product(inds, repeat=4)}
        ric = {(a,b): sum(eps[i]*ri[i,a,i,b] for i in inds)
               for a,b in product(inds, repeat=2)}
        S = sum(eps[i]*eps[j]*v*v for (i,j), v in ric.items())
        K = sum(eps[i]*eps[a]*eps[j]*eps[b]*v*v for (i,a,j,b), v in ri.items())
        def contraction(i,a,j,b):
            return eps[i]*eps[a]*eps[j]*eps[b]*(
                ri[i,a,j,a]*ri[i,b,j,b]+ri[i,a,j,b]*(ri[i,a,j,b]+ri[i,b,j,a]))
        equal(2*sum(contraction(*v) for v in product(inds, repeat=4)), 2*S+3*K)
    R, waveR, S, K, xi = sp.symbols("R waveR S K xi")
    lap2 = waveR/5 + (R**2+2*S)/36 + (S+3*K/2)/45 + S/9-2*S/9
    f = (sp.Rational(1,6)-xi)*R
    v = f**2/8+(lap2-R**2/36-xi*waveR)/24
    equal(v.subs(xi,sp.Rational(1,6))/4-6*waveR/17280,(K-S)/2880)
    # Contract the leading Laurent terms before integration.
    b, kk, ll, kl, j = sp.symbols("b kk ll kl j")
    sigma = -b**2/2
    U = 1+ll*b**2/12
    mixed = (-kk/6)/sigma - (kl*b**2/3-U*b**2*j/6)/sigma**2 - 2*U*b**2/sigma**3
    mixed -= R/12*(b**2/sigma**2-b**2*j/(6*sigma))
    equal(sp.expand(mixed).coeff(b,-4),16)
    equal(3*sp.expand(mixed).coeff(b,-2),kk-4*kl+2*j+4*ll-R)


def sampler():
    m, x, w, v = sp.symbols("m x w v")
    for d, j, k, f in [(3,Q(39,10),Q(429,10),Q(429,350)),
                        (5,Q(35,6),95,Q(4199,4158))]:
        a = (1-m*m)**d
        def integral(a):
            p = sp.Poly(a,m)
            return sum(2*c/sp.Integer(i+1) for (i,), c in p.terms() if i%2 == 0)
        norm = integral(a*a)
        prof = ((1-m**2)**2-(1+m**2)*x**2/2+x**4/16)**d
        equal(integral(sp.diff(a,m)**2),norm*j)
        equal(integral(sp.diff(a,m,2)**2),norm*k)
        equal(integral(a)**2,norm*f)
        equal(integral(sp.diff(prof,x,2).subs(x,0)),-norm*j)
        equal(integral(sp.diff(prof,x,4).subs(x,0)),norm*k)
    equal(sp.integrate(v**3/6,(v,0,w)),w**4/24)
    equal(sp.integrate(-v,(v,0,w)),-w**2/2)
    s, t, R = sp.symbols("s t R")
    f = 1-3*s/8
    equal(2*f*sp.diff(f,s)*t+f**2*(-t**2/2-R),
          2*sp.diff(f,s)**2-(f*t-2*sp.diff(f,s))**2/2-f**2*R)
    equal((sp.Rational(3,2)-sp.Rational(3,4))/(8*sp.integrate(f*f,(s,0,sp.Rational(8,3)))),
          sp.Rational(27,256))
    equal(sp.diff((sp.atan(s)+s/(1+s**2))/2,s),1/(1+s**2)**2)
    equal(sp.diff((1/(s**2-1)-sp.Rational(1,3))/2,s),-s/(s**2-1)**2)


def bounce():
    # Unit sphere harmonics and mode sum.
    z, d, nu = sp.symbols("z d nu")
    K = sp.sin(nu*d)/sp.sin(d)
    equal(sp.trigsimp(sp.diff(K,d,2)+2*sp.cot(d)*sp.diff(K,d)+(nu**2-1)*K))
    b = sp.symbols("b")
    equal((z*b/(1-z*b)-z/b/(1-z/b))/(b-1/b),z/(1-z*(b+1/b)+z*z))
    # Sectional curvatures U = hdot+h² and X = h²+1/a². Check the anomaly.
    U, X, h, eta = sp.symbols("U X h eta")
    equal(12*(U**2+X**2)-9*U**2-3*(U+2*X)**2,-12*X*U)
    rho = X**2/960
    pressure = (-X*U/240+rho)/3
    equal(rho+pressure,-X*(U-X)/720)
    equal(sp.diff(rho,X)*2*h*(U-X)+3*h*(rho+pressure))
    equal(-2*(U-X)-8*eta*(rho+pressure),-2*(1-eta*X/180)*(U-X))
    y = sp.symbols("y",positive=True)
    X = 256*(1+sp.sqrt(1-sp.Rational(1,128)-sp.Rational(95,128)/y**6))
    equal(X-X**2/512,1+95/y**6)
    equal(X.subs(y,1),384)
    equal(X.subs(y,2),256+sp.sqrt(64264))
    v2 = X-384/y**2
    curvature = y*sp.diff(v2,y)/2-384/y**2
    equal(curvature,y*sp.diff(X,y)/2)
    # The independent spatial equation for this scalar plus quantum pressure.
    equal(-2*curvature*(1-X/256),6*95/y**6)
    # Angular Jacobi length on the equatorial inward ray.
    a = sp.Function("a")(d)
    r = a*sp.cos(d)
    radial = sp.diff(sp.diff(r,d)/a**2,d)/a**2
    equal(radial/r,(a*sp.diff(a,d,2)-2*sp.diff(a,d)**2-a**2)/a**6)


def countertests():
    x = sp.symbols("x",real=True)
    A = x/(1+x**2)+sp.atan(x)+sp.pi/2
    C = -2*(3*x-x**3)/(3*(1+x**2)**3)
    equal(sp.diff(A,x),2/(1+x**2)**2)
    equal(sp.diff(C,x),-2*sp.re((1+sp.I*x)**-4).expand(complex=True))
    L, w, t, z = sp.symbols("L w t z")
    equal(w**2/(w*L+2*sp.I*w*t)**4,1/(w**2*(L+2*sp.I*t)**4))
    pole = 1/(z*z-t*t)
    equal(-sp.diff(pole,t,2).subs(t,0),-2/z**4)
    equal(-sp.diff(pole,z,2).subs(t,0),-6/z**4)
    # The scalar winding and the three noncompact components.
    a = sp.Symbol("a")
    grad_squared = 4*a
    potential = -a
    stress = sp.diag(-a,a,a,-3*a)
    classical = sp.diag(0,0,0,grad_squared)-sp.diag(-1,1,1,1)*(grad_squared/2+potential)
    for i in range(4):
        equal(stress[i,i]+classical[i,i])


def conformal_wave():
    s, c, r, C, e = sp.symbols("s c r C e")
    u = sp.Function("u")(s)
    f = sp.Function("f")(s)
    def null(a):
        return C*u**2*sp.diff(a,s)
    Rkk = 2*C**2*u**3*sp.diff(u,s,2)
    projected = null(u*f)**2-null(null((u*f)**2))/6+Rkk*(u*f)**2/6
    equal(projected,C**2*u**6*(sp.diff(f,s)**2-sp.diff(f**2,s,2)/6))
    v = sp.Symbol("v")
    F = ((c-v)/2)*sp.Function("f")((c+v)/2)
    wave = F.subs(v,s-r)-F.subs(v,s+r)
    equal(sp.diff(wave,s,2)-sp.diff(wave,r,2))
    equal(wave.subs(r,c-s),(c-s)*f)
    # Integrated improvement term after discarding compact boundary terms.
    equal(e**2*s**4*sp.diff(f,s)**2-sp.diff(s**4,s,2)*((1+e*f)**2-1)/6,
          -4*e*s**2*f+e**2*(s**4*sp.diff(f,s)**2-2*s**2*f**2))
    R = (s-c)/s
    equal((C*s**2*sp.diff(R,s)).subs({s:-sp.Rational(1,2),c:sp.Rational(1,2)}),C/2)


if __name__ == "__main__":
    for check in (local_curvature, sampler, bounce, countertests, conformal_wave):
        before = n
        check()
        print("PASS",check.__name__, n-before, "identities")
    print("PASS symbolic quantum and optical checks", n)
