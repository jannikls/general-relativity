"""Directed scalar checks for DERIVATIVE.md. No sampling or differentiation by finite differences."""
from fractions import Fraction as Q
from math import ceil, floor, isqrt

from inputs.tails import Interval as I, ex, log_lower

if not __debug__:
    raise RuntimeError("Run without -O")

a = I('.86191', '.86203')
d = I('.5068', '.5071')
D = d**2
A = 1-D
pi = I('3.1415926', Q(22, 7))
n0 = Q('3.5')
p = Q('.145')
q = Q('.512')


def root(x, up=False):
    v = Q(isqrt(floor(x*10**24))+int(up), 10**12)
    assert (v*v >= x if up else v*v <= x)
    return v


def exterior():
    assert D.lo < 1-a.hi**2 < 1-a.lo**2 < D.hi
    assert (2*pi*(1/d-1)).lo > Q('6.1') and (2*pi*(1/d+1)).lo > Q('18.6')
    assert ((1-d)/(pi*D*a)).hi < Q('.72')
    assert Q('.51')*a.hi < Q('.441') < q*a.lo
    assert K(Q('1.8'), False) > 20000
    assert Q('1.05')*126*Q('4.6')*Q('1.75')**2*Q('1.5')*Q('1.8') > 5000
    assert Q('1.25')*(125/Q('1.8')+4)*3*(4+Q('1.5')*Q('1.42')) < 5000
    assert 5000*(Q('3.5')**2+3) > 40000
    assert K(root(Q('3.25')),False) > 40000
    assert 5000*(Q('1.2')**2+Q('.5')**2+3) > 20000
    assert Q('1.8')**2 < Q('3.25')
    rp = 1+d
    assert 1/a.lo < Q('1.17') and (rp/d/a).hi < Q('3.46')
    assert (A*2*d/(2*rp)**2).hi < Q('.09')
    assert (a/rp).hi < Q('.58')
    # Active length and truncated area. u log(b/u^3) <= 3 b^(1/3)/e.
    assert 2*A.hi < Q('1.23')**2
    assert Q('1.23')/Q('5.5') < Q('.224')
    assert Q('1.17')*Q('1.23')+Q('3.46')*3*Q('.19') < Q('3.5')
    assert Q('.19')**3*ex(3+Q('1.755')/Q('3.46')) > Q('.224')
    # Near-horizon left tail of min(V,w^2), middle, infinity.
    assert Q('1.17')*Q('1.23')+Q('3.46')*3*Q('.225')+a.hi/Q('1.23') < Q('4.6')
    assert Q('.225')**3*ex(3) > Q('.224')
    assert (a*Q('5.5')/(2*rp)).hi < Q('1.755')
    # Small x lower measure and tail budget.
    r = rp + I('.5',1)
    assert (2*r*(r**2-A)/(r**2+A)**2).lo > Q('.23')
    assert (Q('.5')*a/(r**2+A)*Q('.23')/3).lo > Q('.0045')
    assert (a/(2*rp)).hi < Q('.3')
    # int_(9+h)^infinity (1+l)^j exp(-.998l) dl <= (10+h)^j exp(-.998(9+h))/.82
    # h >= 1.8. For the D term use h^2 <= 9 exp(2(h-3)/3).
    assert Q('.998') - 2/Q('11.8') > Q('.82')
    assert 30*225*Q('11.8')/(Q('.82')*ex(Q('.998')*Q('10.8'))) < 3
    assert 30*Q('3.5')*Q('11.8')**2*9/(Q('.82')*ex(Q('.998')*Q('10.8')+Q('.8'))) < 4
    assert 85+Q('3.5')*9 < 117
    assert 117+Q('3.5')*Q('1.8') < (122+4*Q('1.8'))*Q('.99')
    # Closing the high-frequency K constant separately.
    assert Q('2.9')**2 > 1+1/Q('.441')**2+3/Q('1.2')**2
    assert Q('2.9')**2*A.hi*2 < 16
    assert Q('.58')*Q('2.9')*Q('1.42') < Q('2.4')


def complex_costs():
    # Scalar inequalities in §§3–4. A modulus interval encloses a complex
    # modulus. For c/a-c' and m/a-m' we use the exact combined fractions.
    ar = I('.8618','.8622')
    dr = I('.5065','.5075')
    assert a.lo-Q('.0001') >= ar.lo and a.hi+Q('.0001') <= ar.hi
    assert 1-ar.hi**2 > dr.lo**2
    assert ar.hi/dr.lo < Q('1.71')
    assert d.lo-Q('.000171') > dr.lo and d.hi+Q('.000171') < dr.hi
    assert 1/ar.lo < Q('1.17') and Q('1.71')/dr.lo < Q('3.4')
    assert (1-dr.lo+Q('.0004'))/dr.lo < Q('.98')
    # c/a-c'=(2d²+d³-1)/(ad³), with minus d³ for m.
    for sign, bound in [(1,Q('3.3')),(-1,Q('5.7'))]:
        r = 2*d**2+sign*d**3-1
        assert (max(-r.lo,r.hi)+(4*dr.hi+3*dr.hi**2)*Q('.000171'))/(ar.lo*dr.lo**3) < bound
    assert ex(Q('.70')) > 2 and Q('.70')**2+Q('.102')**2 < Q('.72')**2
    assert Q('1.17')+Q('3.3')/10+Q('5.7')*Q('.72')+Q('3.4')*Q('.51') < Q('1.99')*4
    assert Q('3.3') < Q('1.99')*Q('1.7')
    assert Q('1.17')+Q('2.34') < 4*Q('.99')
    assert -Q('2.34')*Q('.9')+Q('5.7')*Q('.72')+Q('3.4') < 4*Q('1.99')
    assert ex(Q('.00017'),True)*Q('1.7') < Q('1.71')
    assert Q('2.34')+(Q('3.4')+Q('5.8')+4*Q('1.16'))/(1-Q('.202')**2/2)<17
    assert 17+Q('8.1')*(Q('4.1')+Q('1.71')*Q('2.4')) < 85
    assert ex(Q('2.4')-Q('.001')) > 10
    x = Q('.1')
    r = 1+dr.hi
    assert x/(2*dr.lo-x) < Q('.11')
    z = 1-Q('.202')**2/2
    assert (2*x*x+2*r*x)/(2*(1+dr.lo)*z)<Q('.11')
    gt = 2*x*(x*x+2*r*x+2*dr.hi*r)+2*(x+r)*(2*x*x+2*r*x)+ar.hi**2*x*(2*x+2*dr.hi)
    assert gt/(4*dr.lo*(1+dr.lo)**2*z) < Q('.34')
    assert 1+Q('.11')+Q('.34')+4*Q('.11') < 2
    # Real-axis maximum for k is at the event end. Complex deviation
    # follows by |d-d0|<.000171.
    assert (2*(1+d.hi)+(2+2*dr.hi)*Q('.000171'))/(ar.lo*dr.lo) < Q('7.1')
    assert (2+2*dr.hi)*Q('1.71')/(ar.lo*dr.lo) + Q('7.1')*(Q('1.17')+Q('3.4')) < 60
    assert 2*Q('7.1')*60 < 1000
    assert 2*(1-d.hi)/(a.hi*d.hi)>2
    assert ((2-D.lo)/(a.lo*d.lo))**2+1 < Q('4.2')**2
    assert (1+d.hi)**2/((1+d.lo)*(1-d.hi)**2)<Q('2.7')**2
    assert 1/(1-d.hi) < Q('1.5')**2
    assert Q('2.7')*Q('1.5')*Q('4.2')*a.hi*d.hi/2 < 4
    assert ex(Q('7.2'))>100*Q('1.8')**2
    assert 70000*20*4*ar.hi*dr.hi/2 < 2*10**6
    assert ex(Q('.7'),True)*30 < 90
    assert Q('1.05')*Q('1.5') > Q(42,27)
    assert 4*2/ar.lo*(1+Q(1,12))*((57*2*10**6)**2+1) < 10**19


def geometry(u):
    b = (u-D/u)/2
    r = 1+(u+D/u)/2
    m = (r**2+A)/b
    return m, (r-1)/(2*b)-r/m, D/(4*b**2)


def arc(u):
    b = (u-D/u)/2
    assert (pi*D/(4*b**2)).hi < Q('.1')
    return (pi*((2-D/2)**2 + u**2 + u**4/16 + (D/u)**2 + (D/u)**4/16)/b**2).hi


def lower_arc():
    assert 2*(1+2*A.hi*q*q+1/n0**2) < Q('3.1')
    assert 1+A.hi*p*p < Q('1.02')**2
    rows = (('.81','5.75'),('.81','4.2'),('.93','3.85'),('1.08','3.6'),
            ('1.23','3.45'),('1.38','3.35'),('1.56','3.3'),('1.63','3.3'))
    for i, (l, o) in enumerate(rows):
        l, o = Q(l), Q(o)
        s, t = Q(i,50), min(Q(i+1,50),p)
        ml, gl, cl = geometry(l)
        mr, gr, _ = geometry(o*o/l)
        m = max(ml.hi,mr.hi)
        assert gl.lo > 0 > gr.hi
        b = root(1-m*m*t*t-cl.hi/n0**2)
        length = log_lower(o/l)
        assert b*length*n0 > 1
        assert 2*b*length-arc(o)*t*t+Q('24.7')*s > 3
        cost = 2*m*(4+9*Q('1.02')**2/b**2)*ex(Q('.1')/n0, True)
        if i:
            cost *= 4*t*t/((1-1/ex(Q('12.2')*s*n0))*(1-1/ex(Q('37.2')*s*n0)))
        else:
            cost /= Q('6.1')*Q('18.6')*n0**2
        assert cost*Q('.72')*Q('3.1') < 110*n0*n0
    m, _, _ = geometry(Q('.85'))
    u, g, _ = geometry(Q(3))
    assert 1/p**2+A.hi+3/(p*n0)**2 < m.lo**2/2
    assert ex(Q('1.27')) > 3/Q('.85') and max(m.hi,u.hi)*Q('1.27') < 15
    assert 3/(p*n0)+30 < 36
    assert 4 < u.lo < u.hi < Q('2.3')**2 and max(-g.lo,g.hi) < Q('.02')
    assert 5**2/n0**2+(1+A.hi*q*q)*18**2 < 2*210
    for v in (p,q):
        assert (Q('24.7')-arc(Q(3))*v)*v > 3
    for v in (Q('.21'),q):
        assert (Q('24.7')-arc(Q(3))*v)*v > 4
    assert q*q/ex(n0) < Q('.21')**2
    assert Q('.72')*Q('3.1')*210*Q('.21')**2*4*ex(Q('.1')/n0, True)/((1-1/ex(Q('12.2')*p*n0))*(1-1/ex(Q('37.2')*p*n0))) < 110


def low_modes():
    # r=2 projection and transfer to u=3.
    w = Q('.01')
    for l,r in [(Q('1.52'),Q(2)),(Q(2),Q(4))]:
        dl = (l-1)**2-D
        # lower pointwise V using a shorter left-end strip if necessary
        for i in range(10):
            t = l+(r-l)*i/10
            v = l+(r-l)*(i+1)/10
            assert 2*t*(t*t-A.hi)*((t-1)**2-D.hi)/(v*v+A.hi)**4 > w*w
        assert (r-l)*(r*r+A.hi)/dl.lo < 180
        assert l*l/(l*l+A.hi)**2-r*r/(r*r+A.lo)**2-180*w*w > Q('.05')
    assert 40+20 < 380
    assert (3+D.hi/3)/2+1 < Q('2.55')
    assert (Q('2.55')-2)*(Q('2.55')**2+A.hi)/A.lo < 10
    # w >= .01 allowed point x=1e-5.
    assert Q('.09')*Q('1e-5')*(6+Q('1.2')**2+3) < a.lo**2*w*w/2
    assert ex(12) > Q('1.05e5')
    assert Q('1.05')+3*12 < 40
    assert 3/w+80 <= 380
    assert Q('.02')*190+2*Q('2.3') < 9
    assert 9**2/Q('.5')**2+(1+A.hi*q*q)*190**2 < 2*22500
    assert arc(Q(3))*q < Q('13.4')
    # sinh product >= linear at small w, else e^((H+K)w)/6, maximize w² exp(-11w)
    assert ex(Q('1.34'),True)/(Q('6.1')*Q('18.6')) < Q('.1')
    assert 4/((1-1/ex(Q('1.22')))*(1-1/ex(Q('3.72')))) < 6
    assert 6*4/(121*ex(2)) < Q('.1')
    assert Q('.72')*2*(Q('.5')**2+2*Q('1.2')**2+1)*22500*Q('.5')*Q('.1')*ex(Q('.2'),True) < 40000
    # n=1.5 and 2.5, projected derivative or allowed point.
    for r in (Q(2), Q('3.5')):
        assert ((r*r+A)**2/((r-1)**2-D)).hi < Q('5.6')**2
    assert (Q('3.5')**2+A.hi) < 2*7
    assert Q('2.5') < 1+(3+D.lo/3)/2 < 1+(3+D.hi/3)/2 < Q('2.55')
    assert Q(8,9)/Q('5.6')**2-Q('.11')**2 > Q('.016')
    assert 2/(Q('.016')*Q('1.5')**2) < 56
    u=Q('.65')
    assert geometry(u)[0].lo**2 > 2*(1/Q('.11')**2+A.hi+3/Q('.165')**2)
    xleft = (u-d.hi)**2/(2*u)
    assert Q('1.05')/xleft < ex(Q('4.3')) and Q('1.05')+3*Q('4.3') < 14
    assert 3/Q('.165')+28 < 56
    assert 28*Q('.02')+2*Q('2.3') < 6
    assert 6**2/Q('1.5')**2+(1+A.hi*q*q)*28**2 < 2*480
    assert Q('.72')*2*(Q('2.5')**2+2*Q('1.2')**2+1)*480*Q('2.5')*Q('.1')*ex(Q('.1'),True) < 8000
    # Real-axis transfer bound when chi >= .441 n and chi <= 1.2.
    assert Q('.441')/2 > Q('.22') and Q('2.5')**2+Q('1.2')**2+3 < Q('3.3')**2
    assert ex(4) > 50
    for n in (Q('.5'),Q('1.5'),Q('2.5')):
        h2=n*n+Q('1.2')**2+3
        assert Q('.72')*2*(n*n+2*Q('1.2')**2+1)*2*Q('1.2')/a.lo*((Q('1.02')*4/(Q('.441')*n))**2*h2/(1-Q('.02')**2)+1) < (40000 if n<1 else 8000)


def upper_arc():
    # TAILS section 5 on the enlarged d-range, with omega >= 1.2.
    beta = Q('4.60')
    assert 1/Q('.51')**2+A.hi < beta
    count, radius = 512, Q('.508')
    assert d.hi < radius
    for i in range(-count//2,count//2):
        x = I(2*radius*i/count,2*radius*(i+1)/count)
        yy = D-x**2
        if yy.hi < 0:
            continue
        yy = I(max(0,yy.lo),yy.hi)
        def mul(u,v):
            return u[0]*v[0]-yy*u[1]*v[1], u[0]*v[1]+u[1]*v[0]
        def add(u,v,b=1):
            return u[0]+b*v[0],u[1]+b*v[1]
        def norm(u):
            return u[0]**2+yy*u[1]**2
        r = (x+1,I(1))
        z = (2*(1+x+x**2-D),2*(1+x))
        delta, deriv = (-2*yy,2*x),(2*x,I(2))
        real = 8*yy*(1-D+d*x+d)*(D+d*x+d-1)
        assert z[0].lo > 0 and beta*real.hi < Q('.02')*norm(z).lo**2
        assert 2*r[0].lo*z[0].lo > beta*max(0,x.hi)
        u = add(mul(deriv,z),mul(r,delta),-4)
        g = add(mul(add(delta,mul(r,deriv)),z),mul(mul(r,r),delta),-3)
        assert norm(u).hi < Q('1.25')**2*norm(z).lo**3
        assert norm(g).hi < Q('.85')**2*norm(z).lo**3
    assert pi.hi*d.hi*(beta*Q('1.25')/4+Q('.85')/Q('1.2'))/Q('.98') < 4
    assert ex(2*(4-Q('3.05')*Q('1.2')),True) < 3
    assert ex((Q('18.6')-Q('3.05'))*Q('1.2')) > 10**6
    assert ex(Q('6.1')*Q('1.2')) > 1000
    assert 2*(Q('1.01')*ex(8,True)+1) < 7000
    assert 2*(1/Q('.441')**2+2+1/Q('1.2')**2) < 16
    assert Q('6.1')/a.hi > 7 and Q('.72')*16*7000/a.lo < 100000


def K(h, uv):
    C = Q('1.42')+(0 if uv else Q('1.75')*h)
    return 5000*h*h if uv else Q('1.05')*(125+4*h)*(3+Q('4.6')*h*C)*(4+Q('1.5')*C)


def sums():
    # Use x^j exp(-cx) and an affine upper bound for log(M/S).
    # ratio comparison from n >= 45 supplies the infinite remainder.
    small = middle = uv = Q(0)
    for l in range(46):
        n = l+Q('.5')
        cap = max(Q('1.2'),Q('.441')*n)
        h = root(n*n+cap*cap+3,True)
        M = 10**19*h**7
        if l < 3:
            S = Q(40000 if l==0 else 8000)
            b = Q(55)
            assert M < S*ex(b)
        else:
            S = 110*n**5/ex(3*n)
            b = 55+4*n
            assert M < 110*n**5*ex(b-3*n)
        term = cap*S*(K(h,False)*Q('.26')*b)**5*ex(5,True)
        if l < 3:
            small += term
        elif l < 45:
            middle += term
        else:
            # Degree <=31 in n for the prefactors.
            ratio = (1+1/n)**31/ex(3)
            assert ratio < 1 and (10**19*2**7*n**2/110) < ex(55+n)
            middle += term/(1-ratio)
    # At common chi the number of eligible half-integers is at most 3chi.
    # Split into unit-length intervals starting at 1.2.
    for i in range(21):
        l = Q('1.2')+i
        x = l+1
        h = Q('2.9')*x
        b = 50+11*x
        assert 10**19*h**7 < 10**5*x**3*ex(b-7*x)
        term = 3*x*10**5*x**3/ex(7*l)*(K(h,True)*Q('.26')*b)**5*ex(5,True)
        if i < 20:
            uv += term
        else:
            ratio = (1+1/x)**19/ex(7)
            assert ratio < 1
            uv += term/(1-ratio)
    print("Upper bounds for integral of |d^5/da^5|/5!")
    for label,v in (("low",small),("middle",middle),("UV",uv)):
        print(label,ceil(v/10**32),"x 1e32")
    return small+middle+uv


def verify():
    exterior()
    complex_costs()
    lower_arc()
    low_modes()
    upper_arc()
    answer = sums()
    assert answer < 21*10**38
    print("D5 < 2.1e39 on [.86196, .86198]")


if __name__ == '__main__':
    verify()
