"""Directed rational checks for the bounds in UV.md and ANGULAR.md."""
from fractions import Fraction as Q
from math import factorial, isqrt

# a lower endpoint, eta lower bound, K lower bound, N upper bound, cutoff
ROWS = (
    (".70",   ".685",  "2.515",  2233, "31"),
    (".80",   ".975",  "4.188",   678, "18"),
    (".8619", "1.143", "6.107",   349, "12"),
    (".90",   "1.253", "8.131",   226, "8.5"),
    (".95",   "1.447", "13.839",  130, "4.8"),
    (".99",   "1.735", "38.257",   71, "1.7"),
)

def require(condition, label):
    if not condition:
        raise ArithmeticError(label)

def pi_bounds():
    # arctan(1/2) + arctan(1/3) = pi/4
    def partial(n):
        return 4*sum(Q((-1)**i, (2*i+1)*j**(2*i+1))
                     for j in (2,3) for i in range(n))
    return partial(20), partial(21)

def sqrt_up(x):
    den = 10**12
    s = isqrt(x.numerator*den**2 // x.denominator)
    return Q(s if Q(s*s,den**2) == x else s+1, den)

def check_constants():
    pl, ph = pi_bounds()
    require(Q("3.14159265") < pl < ph < Q(22,7), "pi")
    # Positive exponential series with geometric tail after term 15.
    require(sum(ph**i/factorial(i) for i in range(16))
            + ph**16/factorial(16)/(1-ph/17) < 24, "exp(pi)")
    require(Q(".14")**2 < 1-Q(".99")**2 and
            Q(".715")**2 > 1-Q(".70")**2, "d range")
    require((5-3*Q(".7")**2)**2/32 < Q(".39") and
            (5-3*Q(".75"))**2/32 < Q(".24") < 2*Q(".14")*Q(".86"),
            "imaginary part")
    require((2*Q("1.8"))**2 > 2*(Q(5,2))**2, "large c")
    require(Q(".7")/(2*(1-Q(".715"))) < Q(4,3), "p < 5w")
    require(16*pl**2*(1-Q(".715")) > 40, "flux measure")
    require(1+Q(1)+Q(1,2)>2 and 2**12>100, "thermal")
    require((1+Q(1,100)+Q(1,24))**2/(1-Q(1,100)**2)
            + Q(1,2)/(1-Q(1,2)**2)/24**2 < 2, "square")
    return pl

def bound(row, pl):
    a, eta, k, n, w = map(Q,row)
    d = sqrt_up(1-a*a)
    u = min(Q(1,2),d)
    s = 2*u*(1-u)
    c = 2*a*a
    t = 2*d*(1+d)
    require(0 < eta <= (c-s)/a, "eta")
    require(0 < k <= 2*pl*(1-d)/d, "K")
    num = (c+t)**2 + 2*d*d*(9-3*a*a+2*c)
    den = min((c-s)**2,c*c/2)
    require(n >= 24*num/den >= 24, "variation factor")
    require(w>=1 and w*k>=9, "cutoff")
    # Positive partial sums bound exp from below. No floating point.
    y = w*k/128
    exp_lower = sum(y**i/factorial(i) for i in range(11))**128
    err = 11*n**2*w**4/exp_lower
    require(err < Q(1,10**20), "tail")
    return err

def check_angular(pl):
    # The first eligible half-integer is n=80.5. Weaken to 80 in the constants.
    n, t, d2, r = Q(80), Q(1,40), Q(".51"), Q("2.3")
    e = 1-1/(4*n*n)
    require(min(4*Q(".14")*Q("1.14"),-2*r**3+6*r**2-2*r-2)>Q(".63"),
            "h1")
    require(Q(".63")*e - 9*t**2*r**3 - 24*r**2/n**2>0,"inner derivative")
    require((6-6*(r-1)**2)*e + (4-2*e) + (24*t+126/n**2)*r < 0 and
            12*(r-1)*e > 24*t+126/n**2, "outer derivative")
    require(5+28+13+80 == 126, "geometric potential derivative")
    require(Q(".97")**2 < 1-2*t and 1+2*t+t*t < Q("1.03")**2, "nu")
    b = Q(".68")
    def B(u):
        return (u-d2/u)/2
    def M(u):
        return ((1+u/2+d2/8)**2+1)/((u-d2/4)/2)
    for left,right,m0 in [(Q(4),Q(8),7),(Q(8),Q(25),15)]:
        require(max(M(left),M(right))<m0, "A/B")
        require(1-2*t-(t*m0+1/B(left))**2-d2/(4*B(left)**2*n*n)>b*b,
                "barrier")
    require((1+d2/16)/(2*(1-d2/16))<1, "log derivative")
    x = Q(3,7)
    delta = Q(".91")
    require(2*sum(x**i/i for i in [1,3,5]) > delta, "log(5/2)")
    require(b*n*delta>2 and b*n/2>2 and 2*b*delta>Q("1.23"), "hyperbolic")
    require(15*(16+36*(Q("1.03")/b)**2)/(2*Q(".97")) < 800, "energy")
    q0, p0 = Q(".525"), Q("1.36")
    require(t+Q(1,2)<=q0 and t+Q(4,3)<p0, "frequency")
    require(2*(q0+t)*800/2**80 < Q(1,5), "current normalization")
    u = Q(10)
    moment = (1+2*t)**2 + t*t*sum(v*v+v**4/16 for v in (u,d2/u))
    require(Q(22,7)*(moment+d2/(4*n*n))/(B(u)**2*Q(".97")) < Q(".21"),
            "continuation")
    am = 2*pl*(1-Q(".715"))/Q(".715")
    ap = 2*pl*(1+Q(".715"))/Q(".715")
    require(1/am<Q(".4") and 1/ap<Q(".1"), "hyperbolic factors")
    require((2*p0+Q(".4")/n)*(2*q0+Q(".1")/n)+Q(".04")/n**2 < 4,
            "current conversion")
    require(2*(1+t*t+1/n**2)<3, "angular span")
    k = Q("1.02")
    n0 = n+Q(1,2)
    def exp_down(x):
        return sum((x/128)**i/factorial(i) for i in range(11))**128
    ratio = (1+1/n0)**4/exp_down(k)
    require(ratio<1, "geometric ratio")
    tail = 15*n0**4/exp_down(k*n0)/(1-ratio)
    require(tail < Q(23,10**28), "angular tail")

def check():
    pl = check_constants()
    print("a_min eta_min K_min N W upper_in_units_1e-24")
    for row in ROWS:
        upper = bound(row,pl)*10**24
        print(*row,-(-upper.numerator//upper.denominator))
    check_angular(pl)
    print("PASS rational inequalities for UV and angular regions only")

if __name__ == "__main__":
    check()
