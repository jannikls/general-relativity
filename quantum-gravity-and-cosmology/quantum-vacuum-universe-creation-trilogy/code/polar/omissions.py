"""Directed rational audit of every omitted region. See TAILS.md."""
from fractions import Fraction as Q
from math import floor, ceil, isqrt

if not __debug__:
    raise RuntimeError("Run without -O")

BRACKET = ['0.86196985951', '0.86196985954']
FIRST = [20, 20, 20, 31, 38, 42, 45, 48, 48, 51, 51, 53, 53, 55, 55]
N, W = Q('15.5'), Q('7.8')
H, K = Q('6.11'), Q('18.67')  # thermal lower bounds
P, SCALE = Q(22, 7), Q('.611')  # upper bounds
CHARGE = Q('2.2e-15')


class Interval:
    """Closed rational intervals. Only positive denominators are needed."""
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = Q(hi) if hi is not None else self.lo
        assert self.lo <= self.hi

    def __add__(self, other):
        b = interval(other)
        return Interval(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = interval(other)
        values = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = interval(other)
        assert b.lo > 0
        return self * Interval(1/b.hi, 1/b.lo)

    def __rtruediv__(self, other):
        return interval(other) / self

    def __pow__(self, k):
        assert isinstance(k, int) and k >= 0
        if k % 2:
            return Interval(self.lo**k, self.hi**k)
        ends = self.lo**k, self.hi**k
        return Interval(0 if k and self.lo <= 0 <= self.hi else min(ends), max(ends))


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


d = Interval('.5069595262', '.5069595263')
D = d**2
A = 1-D  # spin squared


def edge(j):
    return Q(3, 2)**j / 10**10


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
    assert (4*pi/d).hi < 25 and ((1-d)/(pi*D)).hi < SCALE
    assert Q('0.51')*(N-1) < W < Q('0.51')*N
    assert len(FIRST) == 15 and FIRST[:3] == [20]*3
    assert all(20 <= j <= 57 and edge(j) < W for j in FIRST)
    assert 2*(1+2*A.hi*Q('.18')**2+1/Q('3.5')**2) < 3
    assert 2*(1+2*A.hi*Q('0.51')**2+1/N**2) < 3
    assert 1+A.hi*Q('.18')**2 < Q('1.02')**2
    assert ex(2*H*N/50) > Q(50, 3) and ex(2) > 3
    assert ex(Q('.1')/Q('3.5'), True) < Q('1.03') < 5*Q('.47')**2


def ex(x, upper=False):
    """Bound exp(x) from below by default, above if requested."""
    assert 0 <= x <= 256
    outward = ceil if upper else floor
    y = Q(outward(x*10**14), 256*10**14)
    s = t = Q(1)
    for i in range(1, 25):
        t *= y/i
        s += t
    if upper:
        s += 2*t*y/25
    for _ in range(8):
        s = Q(outward(s*s*10**42), 10**42)
    return s


def log_lower(x):
    assert x > 1

    def series(v):
        a = (v-1)/(v+1)
        assert 0 <= a <= Q(1, 3)
        return 2*sum(a**j/j for j in range(1, 32, 2))

    multiples = 0
    while x > 2:
        x /= 2
        multiples += 1
    return Q(floor((series(x)+multiples*series(Q(2)))*10**12), 10**12)


def exterior():
    # Polynomials in r-r_+. Positive coefficients up to power 2,
    # negative from power 4 on. The cubic coefficient is unrestricted.
    def mul(p, q):
        r = [Interval(0)]*(len(p)+len(q)-1)
        for i, u in enumerate(p):
            for j, v in enumerate(q):
                r[i+j] = r[i+j] + u*v
        return r

    def diff(p):
        return [i*u for i, u in enumerate(p) if i]

    r = [1+d, 1]
    delta = [0, 2*d, 1]
    a = [2*(1+d), 2*(1+d), 1]
    # Geometric numerator K=2r(r^2-a^2)+a^2 Delta.
    geom = mul([2*t for t in r], [a[0]-2*A, a[1], 1])
    for i, t in enumerate(delta):
        geom[i] = geom[i] + A*t
    for b in (mul(delta, mul(a, a)), mul(delta, geom)):
        first, second = mul(diff(b), a), mul(b, diff(a))
        assert len(first) == len(second)
        coeff = [s-4*t for s, t in zip(first, second)]
        assert all(t.lo > 0 for t in coeff[:3])
        assert all(t.hi < 0 for t in coeff[4:])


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
    return SCALE*(Q('1.10')/n if fixed else 3)*pref*(t-s)*cost


def original_low():
    rows = [('.91', 200), ('.82', 60), ('.76', 30), ('.76', 20),
            ('.73', 12), ('.67', 12), ('.67', 7), ('.64', 7),
            ('.67', '5.2'), ('.64', '5.6'), ('.76', '4.4'), ('.76', '4.4')]
    assert len(rows) == len(FIRST)-3
    cost = Q(0)
    for l, (a, u) in enumerate(rows, 3):
        n = l+Q(1, 2)
        cost += 3*n/Q('1.10')*barrier(n, 0, edge(FIRST[l])/n, a, u, True)
    return cost


def high():
    rows = [('.67', '5.2'), ('.76', '4.4'), ('.94', '3.8'),
            ('1.06', '3.6'), ('1.27', '3.4'), ('1.39', '3.4'),
            ('1.63', '3.2'), ('1.87', '3.2'), ('2.23', '3.2')]
    assert len(rows) == 9
    return barrier(N,0,Q(1,50),*rows[0],False) + sum(
        barrier(N,Q(i,400),Q(i+1,400),a,u,False)
        for j,(a,u) in enumerate(rows[1:],1) for i in range(8*j,8*j+8))


def mid():
    p, q = Q('.18'), ratio
    m, _, _ = geometry(Q(1))
    u, g, _ = geometry(Q(3))
    assert 1/p**2 + A.hi + 3/(p*N)**2 < m.lo**2/2
    assert 2/(1+d.lo)+A.hi/(1+d.lo)**2 < 3
    assert ex(Q('1.1')) > 3 and max(m.hi, u.hi)*Q('1.1') < Q('10.2')
    assert 3/(p*N)+2*Q('10.2') < 23
    assert 4 < u.lo <= u.hi < Q('2.3')**2
    assert max(abs(g.lo), abs(g.hi))*Q('11.5')+2*Q('2.3') < 6
    assert 36/N**2+(1+A.hi*q*q)*Q('11.5')**2 < 162
    C = arc(Q(3))
    xs = [p, Q('.19'), Q('.21'), Q('.30'), q]
    cost = Q(0)
    for s, t in zip(xs, xs[1:]):
        k = min((H+K-C*s)*s, (H+K-C*t)*t)
        cost += SCALE*3*5*81*(t-s)*t*t*moment(N, 6, k)
    return cost


def ultraviolet(cal=False):
    beta = Q('4.7' if cal else '4.60')
    assert 1/ratio**2+A.hi < beta
    assert 2*(beta+A.hi+1/W**2) < (12 if cal else 11)
    # Interval pairs represent u+i y v. Use y^2 = d^2-x^2.
    count = 512
    radius = Q('.507')
    assert d.hi < radius
    for i in range(-count//2, count//2):
        x = d*Interval(Q(2*i,count), Q(2*i+2,count))
        yy = D-x**2
        if yy.hi < 0:
            continue
        yy = Interval(max(0, yy.lo), yy.hi)

        def mul(u, v):
            return u[0]*v[0]-yy*u[1]*v[1], u[0]*v[1]+u[1]*v[0]

        def add(u, v, weight=1):
            return u[0]+weight*v[0], u[1]+weight*v[1]

        def norm(u):
            return u[0]**2+yy*u[1]**2

        r = (x+1, Interval(1))
        a = (2*(1+x+x**2-D), 2*(1+x))
        delta, deriv = (-2*yy, 2*x), (2*x, Interval(2))
        real = 8*yy*(1-D+d*x+d)*(D+d*x+d-1)
        assert a[0].lo > 0 and beta*real.hi < Q('.02')*norm(a).lo**2
        assert 2*r[0].lo*a[0].lo > beta*max(0, x.hi)
        p = add(mul(deriv, a), mul(r, delta), -4)
        g = add(mul(add(delta, mul(r, deriv)), a), mul(mul(r, r), delta), -3)
        limits = [('0.26','0.28'),('0.50','0.45'),('1','0.75'),('1.25','0.85')]
        pc,gc = map(Q,limits[1-(i//(count//4))])
        assert norm(p).hi < pc**2*norm(a).lo**3, (i,pc)
        assert norm(g).hi < gc**2*norm(a).lo**3, (i,gc)
    # Both |1-beta Delta/A^2| and its square root are >= .98.
    mean = lambda k: sum(Q(r[k])*n for r,n in zip(limits,[2,1,1,2]))/6
    growth = P*d.hi*(beta*mean(0)/4+mean(1)/W)/Q('.98')
    assert growth < Q('1.53')
    assert ex(H*W/2-Q('1.53')) > 2
    assert ex((K-H/2)*W) > 10**6 and ex(H*W) > 10**6
    assert (1+Q('2e-6'))**2/(1-Q('1e-12')) < Q('1.01')**2
    assert 2*(ex(Q('3.06'), True)*Q('1.01')**2+Q('.001')) < 44
    polynomial = W**3/H+3*W**2/H**2+6*W/H**3+6/H**4
    return SCALE*(12 if cal else 11)*44*polynomial/ex(H*W)


def infrared(cal=False):
    w, eps = Q('1e-6'), edge(FIRST[0])
    assert 0 < eps < w

    def a(r):
        return r**2+A

    def delta(r):
        return r**2-2*r+A

    def h(r):
        return r**2/a(r)**2

    m = Q('1.455' if cal else '1.52')
    assert m > 1+d.hi
    for l, r in [(m, Q(2)), (Q(2), Q(4))]:
        assert 2*l*(l*l-A.hi)*delta(l).lo > a(r).hi**4*w*w
        assert (r-l)*a(r).hi/delta(l).lo < 180 and (r-l)/a(r).hi > Q('.1')
        assert h(l).lo-h(r).hi > Q('.06' if cal else '.069')
    assert A.hi+a(2).hi**2/A.lo < 32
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
    for l, B in enumerate((34 if cal else 30, 8, 4)):
        L = l*(l+1)
        assert (Q('.06' if cal else '.069')+Q('.1')*L-180*w*w)*B > 2
        assert 2*(L+2*A.hi*w*w+1) <= 16
        p = ((1+D.hi/3)/(1-D.hi/3)) if l == 2 else Q(1)
        W0 = A.lo*(2*l+1)
        norm = 2*p*p*(B*B/a(2).lo+16*a(2).hi/W0**2)
        T = Q(196) if l == 0 else B*(B*w+Q('1.3'))/Q('.13')
        J = 32*P*norm*ex(4*P*p*32*w*w/W0, True)
        total += Q("1.10")*(l+Q(1,2))*(J+(29 if cal else 25)*T)/(2*H*K)
    return SCALE*total*eps**3/3


def low():
    rows = [('.99','532.8'),('.85','140.3'),('.79','72'),('.73','40.64'),
            ('.71','25.23'),('.69','25.23'),('.67','15.67'),('.65','15.67'),
            ('.63','10.7'),('.63','11.77'),('.63','8.04'),('.61','8.04'),
            ('.61','8.84'),('.61','8.84')]
    return sum(barrier(l+Q(1,2),0,edge(FIRST[l])/(l+Q(1,2)),a,u,True)
               for l,(a,u) in enumerate(rows[:len(FIRST)-3],3))

def verify():
    from panels import START
    global FIRST,N,W,ratio
    FIRST=[20,20,20,31,38,42,45,48,48,51,51,53,53,55,55]
    N,W=Q('15.5'),Q('7.8')
    constants()
    exterior()
    Wnew=Q(5,2)+Q(33*53,270)
    cap={}
    for name,FIRST,N,W,ratio,budget in [
            ('wide',FIRST,N,W,Q('.51'),Q('1.68e-15')),
            ('refine',START[:15],N,W,Q('.51'),Q('5.17e-17')),
            ('center',START,Q('17.5'),Wnew,Q('.515'),Q('1.92e-19'))]:
        assert len(FIRST)==N-Q(1,2) and FIRST[:3]==[FIRST[0]]*3
        assert all(16<=j<=57 and edge(j)<W for j in FIRST)
        assert ratio*(N-1)<W<ratio*N and 2*(1+2*A.hi*ratio**2+1/N**2)<3
        for l,j in enumerate(FIRST[:3] if name=='wide' else FIRST):
            c=A.hi*edge(j)**2
            gap=max(2,2*l)
            n=l+Q(1,2)
            assert c<gap and (c+(1+l*(l+1)+c)*c/(gap-c))**2<Q('.048')**2*n
            assert Q('1.048')**2<Q('1.10')
        costs=infrared(),(original_low() if name=='wide' else low()),high(),mid(),ultraviolet()
        print(name,'in 1e-22 F',*(ceil(c*10**22) for c in costs),'sum <',ceil(sum(costs)*10**22))
        assert min(costs)>0 and sum(costs)<budget
        cap[name]=budget
    return cap

if __name__=='__main__':
    verify()
