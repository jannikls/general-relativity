"""Independent rational checks of the compact stress and optical test."""
from fractions import Fraction as Q
from math import factorial, isqrt

if not __debug__:
    raise RuntimeError("Run without -O")

M, N, h = 10**38, 10**36, Q(1, 1000)
# Deliberate outward endpoints around spin.ref()
beta_lo = Q("1.95634794739045e-80")
beta_hi = Q("1.95634794739130e-80")


def root(a, order=2, digits=55):
    assert a > 0 and order in (2, 4)
    d = 10**digits
    m = isqrt(int(a*d**order))
    if order == 4:
        m = isqrt(m)
    lo, hi = Q(m, d), Q(m+1, d)
    assert lo**order <= a < hi**order
    return lo, hi


def show(label, lo, hi, places):
    def fmt(n):
        s = str(n).zfill(places+1)
        return s[:-places] + "." + s[-places:]
    assert 0 < lo < hi
    d = 10**places
    print(label, "[" + fmt(int(d*lo)) + "," + fmt(-((-d*hi)//1)) + "]")


def atan_inv(n):
    def part(m):
        return sum(Q((-1)**j, n**(2*j+1)*(2*j+1)) for j in range(m))
    return part(28), part(29)


def stress(Llo, Lhi):
    a0, a1 = atan_inv(5)
    b0, b1 = atan_inv(239)
    p0, p1 = 16*a0-4*b1, 16*a1-4*b0
    assert Q("3.14") < p0 < p1 < Q(22, 7)
    assert Q(1, 10**74) < h/Lhi**2 < 4*h/Llo**2 < Q(1, 10**72)
    assert 4*10**18*10**37 < 10**56
    assert sum(Q(130**j, factorial(j)) for j in range(200)) > 10**56

    # Paired sphere image, small-v bounds, then the small-y integral.
    assert Q(2*3*factorial(6)*2, 9**4) < 4
    assert 2+3*4 <= 14 and 1+3*4 <= 20
    assert 2*2*4**2*2 == 128 and 2*6*4**2*2 == 384
    first = Q(20, 3) + Q(22*128, 3) + 14*384
    assert first + 130*Q("4e-18") < 6400

    # Spectral and large-y bounds, including the exponential tails.
    moment2 = 2*(2+4)  # sum n^2/2^(n-1)
    moment4 = 2*(1+11*Q(1, 2)+11*Q(1, 4)+Q(1, 8))*16
    assert moment2 == 12 and moment4 == 300
    assert 16 < Q(5, 2)**2*p0
    assert Q(5, 2)*moment2+1 < 40
    assert Q(5, 2)*(Q(3, 2)*moment2+moment4) < 1000
    assert (Q(5, 2)*3)**2*4*p1 < 40**2
    tail = 2*40*(Q(1000, 3)+40) + Q(1, 3)
    assert tail < 30000 and Q(36400, 16)/p0**2 < 250
    err = Q("1e-15")
    assert 250*Q("4e-18") <= err
    t = Q(1, 6)
    assert -Q(4, 3)*(t*t*(1-t)**2-Q(1, 30)) == Q(91, 4860)
    kap0, kap1 = Q(91, 4860)*p0**2, Q(91, 4860)*p1**2
    low, high = 4*p0*(kap0-err), 4*p1*(kap1+err)
    assert 1 < low < high < 16
    assert Q("1.2344647212957")**4 < low < high < Q("1.2344647212959")**4
    show("d/(N/H^2)^(1/4)", root(low, 4)[0], root(high, 4)[1], 15)
    # Optional Gaussian fluctuation bound in the particular original sampling.
    # exp(-.49) <= reciprocal of a positive truncation, exp(.25) < 4/3.
    r = 1/(1+Q(".49")+Q(".49")**2/2)
    assert Q(3, 2)/p0*r*(1+r)/(1-r) < 3
    assert 3*2*4**2 < 100 and kap0-err > Q(".14")
    assert 4*Q(4, 3)*10**4 < (2000*Q(".14"))**2
    print("Stress error < 1e-15 in d^4(q-p), sampled relative deviation < 2e-15")


def crit_sign(k):
    # sqrt(k)*sinh(sqrt(k)) - h*cosh(sqrt(k))
    m = 9
    terms = [(2*j-h)*k**j/factorial(2*j) for j in range(m+1)]
    assert h <= k <= 4*h and 2*4*h/((2*m+2)*(2*m+1)) < Q(1, 2)
    return sum(terms[:-1]), sum(terms[:-1])+2*terms[-1]


def verify():
    x0, x1 = root(Q(".19"))
    Llo, Lhi = 2*M*(1-x1)/999, 2*M*(1-x0)/999
    stress(Llo, Lhi)
    k = 4*h
    w = h*h/k
    mid = h/k*sum(w**j/(2*j+1) for j in range(13))
    top = mid+h/k*w**13/(27*(1-w))
    assert Q(".25002083645") < mid < top < Q(".25002083647")
    show("t*", mid, top, 24)
    D0, D1 = root(1-w)
    assert D0 > Q(".9998")
    show("D*", D0, D1, 24)
    e0, e1 = N*k/Lhi**2, N*k/Llo**2
    assert e1 < Q("1e-36")
    show("N max|R_abcd| in units of 1e-37", e0*10**37, e1*10**37, 17)
    assert k/4-N*beta_hi/3 > Q(".00062099201136")
    assert k/4-100*beta_hi/3 > Q(".00068417663936")
    A0, A1 = k/(N*beta_hi), k/(N*beta_lo)
    show("A_min in units of 1e41", A0/10**41, A1/10**41, 12)
    show("A_min * 1e-36", A0/10**36, A1/10**36, 7)
    show("A_min * eps_min", e0*A0, e1*A1, 7)
    assert e0*A0 > 60000
    lo, hi = h, 4*h
    assert crit_sign(lo)[1] < 0 < crit_sign(hi)[0]
    for _ in range(74):
        m = (lo+hi)/2
        a, b = crit_sign(m)
        if b < 0:
            lo = m
        else:
            assert a > 0
            hi = m
    show("k_crit", lo, hi, 23)
    lower = lo**2/(Lhi**2*beta_hi)
    upper = hi**2/(Llo**2*beta_lo)
    assert 4000 < lower < upper < 4100
    show("optimal product infimum for compact turns before t=1", lower, upper, 8)


if __name__ == "__main__":
    verify()
