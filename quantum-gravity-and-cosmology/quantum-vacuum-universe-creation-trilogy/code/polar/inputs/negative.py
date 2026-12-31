"""Rational audit of absolute grid omissions over the whole spin range [.87,.99]."""
from fractions import Fraction as Q
from math import floor, ceil, isqrt

from tails import Interval, edge, ex, log_lower

if not __debug__:
    raise RuntimeError("Run without -O")

BRACKET = ['0.87', '0.99']
FIRST = [33, 33, 33, 44, 47, 49, 51, 52, 53, 54]
N, W = Q('10.5'), Q('4.5')
H, K = Q('6.45'), Q(19)
P, SCALE = Q(22, 7), Q(14)
CHARGE = Q('1.1e-6')
d = Interval('.141', '.4931')
D = d**2
A = 1-D


def constants():
    # atan(1/2)+atan(1/3)=pi/4 by the tangent addition formula.
    def atan(k):
        x = sum(Q((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(24))
        return Interval(x, x+Q(1, 49*k**49))
    pi = 4*(atan(2)+atan(3))
    assert Q('3.1415926') < pi.lo <= pi.hi < P
    left, right = map(Q, BRACKET)
    assert 0 < d.lo and D.lo < 1-right**2 < 1-left**2 < D.hi < 1
    assert (2*pi*(1/d-1)).lo > H and (2*pi*(1/d+1)).lo > K
    assert (4*pi/d).hi < 90 and ((1-d)/(pi*D)).hi < SCALE
    assert Q('.45')*(N-1) < W < Q('.45')*N
    assert len(FIRST) == 10 and FIRST[:3] == [33]*3
    assert all(33 <= j <= 57 and edge(j) < W for j in FIRST)
    assert 2*(1+2*A.hi*Q('.18')**2+1/Q('3.5')**2) < 3
    assert 2*(1+2*A.hi*Q('.45')**2+1/N**2) < 3
    assert 1+A.hi*Q('.18')**2 < Q('1.02')**2
    assert ex(2*H*N/50) > Q(25, 2) and ex(2) > 3
    assert ex(Q('.1')/Q('3.5'), True) < Q('1.03') < 5*Q('.46')**2


def exterior():
    # Verify the polynomial identities at > degree-many values of d.
    # B'A-4BA' has d-degree at most 8, since A,Delta,K have degrees <=2,2,4.
    def coefficients(t):
        u = 1+t
        return [
            [16*t*u**3, 16*u**4, 8*u**2*(4+t-2*t**2),
             -8*u**2*(2*t**2+6*t-3), -20*t*u*(2*t+3),
             -12*u*(3*t+1), -2*(7*t+4), -2],
            [16*t**2*u**3, 16*t*u**2*(3+3*t-4*t**2),
             8*u**2*(3+t*(12-22*t)+2*t**3),
             16*u*(2*t**3-12*t**2-3*t+3), 20*t*(t-6)*u,
             4*(t**2-9*t-6), -6],
        ]

    def mul(p, q):
        r = [0]*(len(p)+len(q)-1)
        for i, u in enumerate(p):
            for j, v in enumerate(q):
                r[i+j] += u*v
        return r

    def diff(p):
        return [i*u for i, u in enumerate(p) if i]

    for t in range(9):
        r = [1+t, 1]
        delta = [0, 2*t, 1]
        a = [2*(1+t), 2*(1+t), 1]
        geom = mul([2*x for x in r], [a[0]-2*(1-t*t), a[1], 1])
        for i, x in enumerate(delta):
            geom[i] += (1-t*t)*x
        for b, expected in zip((mul(delta, mul(a, a)), mul(delta, geom)), coefficients(t)):
            first, second = mul(diff(b), a), mul(b, diff(a))
            assert len(first) == len(second)
            assert [x-4*y for x, y in zip(first, second)] == expected
    for vals in coefficients(d):
        assert all(t.lo > 0 for t in vals[:3])
        assert all((t.hi if isinstance(t, Interval) else t) < 0 for t in vals[4:])


def geometry(u):
    h = (u-D/u)/2
    r = 1+(u+D/u)/2
    m = (r**2+A)/h
    return m, (r-1)/(2*h)-r/m, D/(4*h**2)


def arc(u):
    mean = (2-D/2)**2 + u**2+u**4/16+(D/u)**2+(D/u)**4/16
    h = (u-D/u)/2
    assert (P*D/(4*h**2)).hi < Q('.1')
    return (P*mean/h**2).hi


def moment(n, p, k, fixed=False):
    first = n**p / ex(n*k)
    if fixed:
        return first
    ratio = (1+1/n)**p / ex(k)
    assert n == N and 0 < ratio < 1
    return first / (1-ratio)


def barrier(n, s, t, left, center, fixed):
    left, center = Q(left), Q(center)
    m1, g1, c = geometry(left)
    m2, g2, _ = geometry(center**2/left)
    assert g1.lo > 0 > g2.hi and 0 <= s < t <= Q('.18')
    m = max(m1.hi, m2.hi)
    b2 = 1-m*m*t*t-c.hi/n**2
    assert b2 > 0
    b = Q(isqrt(floor(b2*10**24)), 10**12)
    length = log_lower(center/left)
    assert b*length*n > 1 and b*b <= b2
    rate = 2*b*length-arc(center)*t*t
    pref = 2*m*(4+9*Q('1.02')**2/b**2)
    if s:
        assert s*n >= N/50
        cost = 5*t*t*moment(n, 4, rate+(H+K)*s, fixed)
    else:
        cost = Q('1.03')*moment(n, 2, rate, fixed)/(H*K)
    return SCALE*3*pref*(t-s)*cost


def low():
    rows = [('.85', '17.8'), ('.75', '10.8'), ('.70', '7.9'), ('.70', '5.9'),
            ('.65', '5.3'), ('.7', '4.8'), ('.75', '4.5')]
    assert len(rows) == len(FIRST)-3
    return sum(barrier(l+Q(1, 2), 0, edge(FIRST[l])/(l+Q(1, 2)), a, u, True)
               for l, (a, u) in enumerate(rows, 3))


def high():
    rows = [('.65', '5.3'), ('.8', '4.3'), ('.95', '3.9'),
            ('1.1', '3.7'), ('1.3', '3.5'), ('1.5', '3.4'),
            ('1.7', '3.4'), ('2.0', '3.3'), ('2.45', '3.3')]
    assert len(rows) == 9
    return sum(barrier(N, Q(j, 50), Q(j+1, 50), a, u, False)
               for j, (a, u) in enumerate(rows))


def mid():
    p, q = Q('.18'), Q('.45')
    m, _, _ = geometry(Q('.6'))
    u, g, _ = geometry(Q(3))
    assert 1/p**2 + A.hi + 3/(p*N)**2 < m.lo**2/2
    assert 2/(1+d.lo)+A.hi/(1+d.lo)**2 < 3
    assert ex(Q('1.61')) > 5 and max(m.hi, u.hi)*Q('1.61') < 54
    assert 3/(p*N)+108 < 110
    assert 4 < u.lo < u.hi < Q('2.3')**2
    assert max(abs(g.lo), abs(g.hi))*55+2*Q('2.3') < 7
    assert 49/N**2+(1+A.hi*q*q)*55**2 < 3800
    C = arc(Q(3))
    xs = [p, Q('.19'), Q('.21'), Q('.30'), q]
    cost = Q(0)
    for s, t in zip(xs, xs[1:]):
        k = min((H+K-C*s)*s, (H+K-C*t)*t)
        cost += SCALE*3*5*1900*(t-s)*t*t*moment(N, 6, k)
    return cost


def arc_polynomials(x, z):
    e = x**2+z
    r = 1+x
    a = 4*((r-z)**2 + r**2*z)
    p = 16*((x*r+z*(1+2*x))**2 + z*(1-x**2+z)**2)
    g = (4*x*r**2-(4*r+2-2*e)*z)**2 + z*(4*r**2+(6+4*x-2*e)*x)**2
    return a, p, g


def arc_identities():
    # Cross-check the reduced real polynomials against direct Gaussian integer
    # products. Every polynomial difference has degree <= 8 in each variable.
    def mul(a, b):
        return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

    def add(a, b, weight=1):
        return a[0]+weight*b[0], a[1]+weight*b[1]

    def norm(a):
        return a[0]**2+a[1]**2

    for x in range(-4, 5):
        for y in range(9):
            e = x*x+y*y
            r = (1+x, y)
            a = add(mul(r, r), (1-e, 0))
            delta = add(a, r, -2)
            deriv = (2*x, 2*y)
            p = add(mul(deriv, a), mul(r, delta), -4)
            g = add(mul(add(delta, mul(r, deriv)), a), mul(mul(r, r), delta), -3)
            assert arc_polynomials(x, y*y) == (norm(a), norm(p), norm(g))
            bar = (a[0], -a[1])
            assert mul(delta, mul(bar, bar))[0] == 8*y*y*(e*(1+x)**2-(1-e)**2)


def arc_proof(x, z, depth=0):
    # z = y^2, D = d^2 = x^2 + z. Compare squared moduli for the upper arc.
    e = x**2+z
    if e.lo > D.hi or e.hi < D.lo:
        return
    a, p, g = arc_polynomials(x, z)
    if p.hi < Q('1.2')**2*a.lo**3 and g.hi < Q('.9')**2*a.lo**3:
        return
    assert depth < 22
    def split(t):
        m = (t.lo+t.hi)/2
        return Interval(t.lo, m), Interval(m, t.hi)
    if x.hi-x.lo >= z.hi-z.lo:
        for xx in split(x):
            arc_proof(xx, z, depth+1)
    else:
        for zz in split(z):
            arc_proof(x, zz, depth+1)


def ultraviolet():
    beta = Q(6)
    assert 1/Q('.45')**2+A.hi < beta
    assert 2*(beta+A.hi+1/W**2) < 15
    assert d.hi*(1+d.hi) < 1-D.hi
    assert 1-d.hi-D.hi > 0 and 4*(2-D.hi) > beta
    arc_identities()
    arc_proof(Interval(-d.hi, d.hi), Interval(0, D.hi))
    growth = P*d.hi*(beta*Q('1.2')/4+Q('.9')/W)
    assert growth < Q('3.1')
    assert ex(H*W/2-Q('3.1')) > 2
    assert ex((K-H/2)*W) > 10**6 and ex(H*W) > 10**6
    assert (1+Q('2e-6'))**2/(1-Q('1e-12')) < Q('1.01')**2
    assert 2*(ex(Q('6.2'), True)*Q('1.01')**2+Q('.001')) < 1020
    polynomial = W**3/H+3*W**2/H**2+6*W/H**3+6/H**4
    return SCALE*15*1020*polynomial/ex(H*W)


def infrared():
    w, eps = Q('6.5e-5'), edge(33)
    assert 0 < eps < w

    def a(r):
        return r**2+A

    def delta(r):
        return r**2-2*r+A

    def h(r):
        return r**2/a(r)**2

    m = Q('1.52')
    assert m > 1+d.hi
    for l, r in [(m, Q(2)), (Q(2), Q(4))]:
        assert 2*l*(l*l-A.hi)*delta(l).lo > a(r).hi**4*w*w
        assert (r-l)*a(r).hi/delta(l).lo < 180 and (r-l)/a(r).hi > Q('.095')
        assert h(l).lo-h(r).hi > Q('.03')
    assert A.hi+a(2).hi**2/A.lo < 34
    assert 4/A.lo < 6 and ex(Q('2.4')) > 9
    assert ex(14) > 1/w and Q('.75')+6*w*14 < 1 and Q('.5')+6*w*14 < Q('.65')
    R = Q('.75')/w
    t = ((2+A.hi/R)/(2*R**2)+A.hi*w**2/R)/w
    assert 0 < t < 1 and t/(1-t) < Q('.01')
    c = 1-(23*w)**2/2
    assert c*(c-Q('.01'))*(h(2).lo-h(10).hi)-Q('.01')*w > Q(1, 7)
    R = Q('.5')/w
    assert 2*A.lo/a(2).hi > Q('.25')+A.hi*w*w and Q('2.17')**2 < a(2).lo
    assert (1-Q('.65')**2/2)*Q('2.17')*(1-1/R)*(1-1/(R-1)**3)/12 > Q('.13')
    assert 2*A.hi/a(2).lo < A.lo
    total = Q(0)
    for l, B in enumerate((70, 10, 4)):
        L = l*(l+1)
        assert (Q('.03')+Q('.095')*L-180*w*w)*B > 2
        assert 2*(L+2*A.hi*w*w+1) <= 16
        p = ((1+D.hi/3)/(1-D.hi/3)) if l == 2 else Q(1)
        W0 = A.lo*(2*l+1)
        norm = 2*p*p*(B*B/a(2).lo+16*a(2).hi/W0**2)
        T = Q(196) if l == 0 else B*(B*w+Q('1.3'))/Q('.13')
        J = 34*P*norm*ex(4*P*p*34*w*w/W0, True)
        total += 16*(J+90*T)/(2*H*K)
    return SCALE*total*eps**3/3


def verify():
    constants()
    exterior()
    keys = ('IR', 'low strips', 'high degrees', 'intermediate', 'UV')
    costs = (infrared(), low(), high(), mid(), ultraviolet())
    print('Uniform absolute omissions, rounded up in units of 1e-12 F')
    print(dict(zip(keys, [ceil(c*10**12) for c in costs])))
    caps = (23991, 157936, 4973, 3679, 833887)
    assert all(0 < c < Q(cap, 10**12) for c, cap in zip(costs, caps))
    assert sum(costs) < Q(1024466, 10**12) < CHARGE
    print('Total rounded up', ceil(sum(costs)*10**12), 'of', CHARGE*10**12)
    return CHARGE


if __name__ == '__main__':
    verify()
