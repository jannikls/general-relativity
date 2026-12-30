"""Directed rational bounds on polar omitted wedges, for the tabulated cases.
Only the analytic estimates identified in POLAR.md enter the proof.
"""
from fractions import Fraction as Q
from math import floor, ceil, isqrt

if not __debug__:
    raise RuntimeError("Disable Python optimization")


def atan_recip(k):
    lo = sum(Q((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(84))
    return lo, lo + Q(1, 169*k**169)


def pi_interval():
    # 4 atan(1/5) - atan(1/239) = pi/4
    a, b = atan_recip(5)
    c, d = atan_recip(239)
    return 16*a-4*d, 16*b-4*c


PI_LO, PI_HI = pi_interval()
p, P = Q('3.141592'), Q('3.141593')
assert p < PI_LO < PI_HI < P


def down(x, size=10**14):
    return Q(floor(x*size), size)


def up(x, size=10**14):
    return -down(-x, size)


def root(x, size=10**14):
    j = isqrt(floor(x*size**2))
    assert j*j <= x*size**2 < (j+1)**2
    return Q(j, size), Q(j+1, size)


def exp_bound(x, upper=False):
    """Directed exp(x). A lower bound may saturate."""
    assert x >= 0
    if not upper:
        x = min(x, Q(256))
    assert x <= 256
    outward = up if upper else down
    v = outward(x)/256
    s = t = Q(1)
    for j in range(1, 25):
        t = t*v/j
        s += t
    if upper:
        s += 2*t*v/25
    for _ in range(8):
        s = outward(s*s, 10**42)
    return s


def log_lower(x):
    def series(v):
        z = (v-1)/(v+1)
        assert 0 <= z <= Q(1, 3)
        return sum(2*z**j/j for j in range(1, 38, 2))

    assert x >= 1
    k = 0
    while x > 2:
        x /= 2
        k += 1
    return down(series(x)+k*series(Q(2)))


def edge(j):
    return Q(3, 2)**j / 10**10


def moment(n, s, k, fixed):
    first = n**s/exp_bound(k*n)
    if fixed:
        return first
    ratio = (1+1/n)**s/exp_bound(k)
    assert 0 < ratio < 1
    return first/(1-ratio)


def constants(a, al, q, W, N):
    D = 1-a
    dl, dh = root(D)
    S, H, K = up((1-dl)/(p*D)), down(2*p*(1/dh-1)), down(2*p*(1/dh+1))
    assert 0 < dl < dh < Q('.601') and 0 < H < K
    assert q*(N-1) < W < q*N
    assert 2*(1+2*a*q*q+1/N**2) < 3 and 2*(1+2*a*al**2+1/Q('3.5')**2) < 3
    assert 1+a*al*al < Q('1.02')**2 and exp_bound(2) > 3
    # Positive first three coefficients and negative terms from degree four
    # for the exterior derivative (factored polynomials in POLAR.md).
    assert 4+dl-2*dh**2 > 0 and 3+12*dl-22*dh**2+2*dl**3 > 0
    assert 0 < dh < 1
    return S, H, K, up(4*P/dl)


def infrared(a, eps, S, H, K, total):
    A = lambda r: r*r+a
    h = lambda r: r*r/A(r)**2
    D = 1-a
    for l, r in [(Q('1.62'), Q(2)), (Q(2), Q(4))]:
        dl = A(l)-2*l
        assert dl > 0 and 2*l*(l*l-a)*dl/A(r)**4 > eps**2
        assert (r-l)*A(r)/dl < 180 and (r-l)/A(r) > Q('.076')
        assert h(l)-h(r) > Q('.040')
    assert a + A(2)**2/a < 36 and 2*a/A(2) < a
    ir = Q(0)
    for l, B in enumerate((51, 11, 5)):
        L = l*(l+1)
        assert 2*(L+2*a*eps**2+1) < 16
        assert B*(Q('.040')+Q('.076')*L-180*eps**2) > 2
        nu = (1+D/3)/(1-D/3) if l == 2 else Q(1)
        W0 = a*(2*l+1)
        norm = 2*nu**2*(B*B/A(2)+16*A(2)/W0**2)
        J = 36*P*norm*exp_bound(4*P*nu*36*eps**2/W0, True)
        ir += S*16*(J*eps**3/3+total*B*eps**2)/(2*H*K)
    return ir


def lower_arc(a, first, S, H, K, al, q, N, low_spin):
    D = 1-a

    def geo(u):
        h = (u-D/u)/2
        r = 1+(u+D/u)/2
        assert h > 0
        m = (r*r+a)/h
        return h, m, (r-1)/(2*h)-r/m

    def arc(u):
        h = geo(u)[0]
        v = D/u
        return P*((2-D/2)**2+u**2+u**4/16+v**2+v**4/16)/h**2, P*D/(4*h*h)

    def band(n, s, t, left, center, fixed):
        left, center = Q(left), Q(center)
        h, ml, gl = geo(left)
        _, mr, gr = geo(center**2/left)
        m = max(ml, mr)
        assert gl > 0 > gr and 0 <= s < t <= al
        b, _ = root(1-(m*t)**2-D/(4*(h*n)**2))
        length = log_lower(center/left)
        assert b*length*n > 1
        G, J = arc(center)
        k = 2*b*length-G*t*t
        pref = 2*m*(4+9*Q('1.02')**2/b**2)
        if s:
            k += (H+K)*s
            cost = 4*t*t*moment(n,4,k,fixed)/((1-1/exp_bound(2*H*s*n))*(1-1/exp_bound(2*K*s*n)))
        else:
            cost = moment(n,2,k,fixed)/(H*K)
        return up(S*3*pref*(t-s)*cost*exp_bound(J/n,True),10**28)

    if low_spin:
        lo = [('1.03',20),('.91',12),('.88',9),('.82','6.4'),('.79','5.6'),('.82',5),('.85','4.8')]
        hi = [('.76','5.6'),('.88','4.6'),('1.06',4),('1.18','3.8'),('1.36','3.6'),('1.57','3.4'),('1.72','3.4'),('2.05','3.4'),('2.38','3.2')]
        start = Q('.75')
    else:
        lo = [('.85','17.8'),('.75','10.8'),('.70','7.9'),('.70','5.9'),('.65','5.3'),('.7','4.8'),('.75','4.5')]
        hi = [('.65','5.3'),('.8','4.3'),('.95','3.9'),('1.1','3.7'),('1.3','3.5'),('1.5','3.4'),('1.7','3.4'),('2.0','3.3'),('2.45','3.3')]
        start = Q('.6')
    low = sum(band(l+Q(1,2),0,edge(first[l])/(l+Q(1,2)),x,u,True)
              for l,(x,u) in enumerate(lo,3))
    high = sum(band(N,Q(j,50),Q(j+1,50),x,u,False) for j,(x,u) in enumerate(hi))
    _, m0, _ = geo(start)
    _, m, g = geo(Q(3))
    assert 1/al**2+a+3/(N*al)**2 < m0*m0/2
    z = [start+(3-start)*j/64 for j in range(65)]
    travel = sum(up(max(geo(x)[1],geo(y)[1])*(y-x)/x) for x,y in zip(z,z[1:]))
    f2 = (3/(al*N)+2*travel)**2/m
    e2 = (abs(g)*(3/(al*N)+2*travel)+2*m)**2/m
    energy = (e2/N**2+(1+a*q*q)*f2)/2
    G, J = arc(Q(3))
    mid = Q(0)
    assert 100*q == int(100*q)
    for j in range(18, int(100*q)):
        s, t = Q(j,100), Q(j+1,100)
        k = min((H+K-G*y)*y for y in (s,t))
        cost = 4*t*t*moment(N,6,k,False)/((1-1/exp_bound(2*H*s*N))*(1-1/exp_bound(2*K*s*N)))
        mid += up(S*3*energy*exp_bound(J/N,True)*(t-s)*cost,10**28)
    return low, high, mid


def upper_arc(a, S, H, K, q, W):
    """Integrated logarithmic norm, two rational charts for the semicircle."""
    beta = 1/q**2+a
    D = 1-a
    dl, dh = root(D)
    G = Q(0)
    # Arc r = 1+x+i y, y >= 0. Rational tangent of half the angle.
    # A and Delta have the form (u + i y v). Real interval pairs are
    # ordered only where the signs used in the formula are fixed.
    for sign in (-1, 1):
        for j in range(128):
            t, u = Q(j,128), Q(j+1,128)
            xl = dl*(1-u*u)/(1+u*u)
            xh = dh*(1-t*t)/(1+t*t)
            if sign < 0:
                xl, xh = -xh, -xl
            yl, yh = 2*dl*t/(1+t*t), 2*dh*u/(1+u*u)
            rl, rh = 1+xl, 1+xh
            x2l, x2h = min(xl*xl,xh*xh), max(xl*xl,xh*xh)
            # Re A, Im A/y, |A|^2
            L, U = 2*(rl+x2l-D), 2*(rh+x2h-D)
            V, R = 2*rl, 2*rh
            assert L > 0 and 2*rl*L > beta*max(0,xh)
            m = L*L+(yl*V)**2
            b = D*rh*rh-a*a
            rea = 8*b*(yh**2 if b>0 else yl**2)
            cap = 1-beta*max(0,rea)/m**2
            assert cap > Q('.85')
            # |A^2-beta Delta| >= lower bound from real and imaginary parts
            l = L*L-(yh*R)**2+2*beta*yl**2
            h = U*U-(yl*V)**2+2*beta*yh**2
            rmin = max(0,l,-h)
            imin = 2*yl*(L*V-beta*xh)
            absden = root(rmin*rmin+imin*imin)[0]
            assert absden > 0
            # Numerators in the upper semicircle calculation, with outward absolute sums.
            def normmax(l1,h1,l2,h2):
                return root(max(abs(l1),abs(h1))**2+yh*yh*max(abs(l2),abs(h2))**2)[1]
            def product(x,y,z,w):
                values = x*z,x*w,y*z,y*w
                return min(values),max(values)
            b0,b1 = product(xl,xh,rl,rh)
            v0,v1 = product(yl*yl,yh*yh,1+2*xl,1+2*xh)
            pmax = 4*normmax(b0+v0,b1+v1,1-x2h+yl**2,1-x2l+yh**2)
            b0,b1 = product(xl,xh,rl*rl,rh*rh)
            v0,v1 = product(xl,xh,6+4*xl-2*D,6+4*xh-2*D)
            gmax = normmax(4*b0-(4*rh+2-2*D)*yh**2,4*b1-(4*rl+2-2*D)*yl**2,
                           4*rl*rl+v0,4*rh*rh+v1)
            part = beta*pmax/(4*root(m)[0]*absden) + gmax/(2*W*m*root(m*cap)[0])
            G += up(2*dh*(u-t)*part/(1+t*t),10**25)
    assert exp_bound(H*W/2-G)>2
    assert exp_bound((K-H/2)*W)>10**6 and exp_bound(H*W)>10**6
    assert (1+Q('2e-6'))**2/(1-Q('1e-12')) < Q('1.01')**2
    factor = 2*(exp_bound(2*G, True)*Q('1.01')**2+Q('.001'))
    poly = W**3/H+3*W**2/H**2+6*W/H**3+6/H**4
    return S*2*(beta+a+1/W**2)*factor*poly/exp_bound(H*W)


def budget(spin, first, W):
    a = Q(spin)**2
    al, N = Q('.18'), Q('10.5')
    q = Q('.5') if W == Q('5.1') else Q('.45')
    assert first[0] == first[1] == first[2] and len(first) == 10
    S,H,K,total = constants(a,al,q,W,N)
    costs = (infrared(a,edge(first[0]),S,H,K,total),
             *lower_arc(a,first,S,H,K,al,q,N,Q(spin)<Q('.87')),
             upper_arc(a,S,H,K,q,W))
    assert all(c>0 for c in costs)
    return tuple(ceil(c*10**18) for c in costs)


def uv_loss(spin,W):
    """The completed square leaves only the explicit Bose term for a lower bound."""
    a = Q(spin)**2
    q = Q('.5') if W == Q('5.1') else Q('.45')
    S,H,_,_ = constants(a,Q('.18'),q,W,Q('10.5'))
    beta = 1/q**2+a
    assert 2*H*W>3
    return ceil(10**18*4*S*(beta+a+1/W**2)*W**3/((exp_bound(2*H*W)-1)*(2*H-3/W)))
