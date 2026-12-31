"""Directed checks for WIDE.md, additional real-axis and summation bounds."""
from fractions import Fraction as Q
from inputs.tails import Interval as I, ex, log_lower

if not __debug__:
    raise RuntimeError("Run without -O")

d = I('.14','.601')
D = d**2
a = I('.7999','.9901')
A = 1-D
pi = Q(22,7)


def arc():
    # Rectangles for x=r.real-1, w=y^2 on upper arc, exploiting x^2+w=d^2.
    # Real expansion by direct multiplication as in inputs/NEGATIVE.md.
    pending = [(I(-d.hi,d.hi),I(0,D.hi))]
    count = 0
    while pending:
        x,w = pending.pop()
        e = x*x+w
        if e.lo>D.hi or e.hi<D.lo:
            continue
        e = I(max(e.lo,D.lo),min(e.hi,D.hi))
        v = 1+x
        z = 4*((v-w)**2+v**2*w)
        real = 8*w*(e*v**2-(1-e)**2)
        p = 16*((x*v+w*(1+2*x))**2+w*(1-x**2+w)**2)
        g = (4*x*v**2-(4*v+2-2*e)*w)**2+w*(4*v**2+(6+4*x-2*e)*x)**2
        if (z.lo>0 and 5*real.hi < Q('.2')*z.lo**2 and p.hi<16*z.lo**3 and g.hi<9*z.lo**3):
            count+=1
            continue
        if x.hi-x.lo>w.hi-w.lo:
            assert x.hi-x.lo > Q('1e-5')
            m=(x.lo+x.hi)/2
            pending.extend([(I(x.lo,m),w),(I(m,x.hi),w)])
        else:
            assert w.hi-w.lo > Q('1e-5')
            m=(w.lo+w.hi)/2
            pending.extend([(x,I(w.lo,m)),(x,I(m,w.hi))])
    print("upper-arc accepted rectangles",count)
    assert 1/Q('.51')**2+A.hi < 5
    assert pi*d.hi/Q('.8')*(5+3)<19
    assert 4*(2-D.hi)>5 and 1-D.hi-Q('.25')>0


def geometry(u):
    b = (u-D/u)/2
    r = 1+(u+D/u)/2
    m = (r**2+A)/b
    return m, (r-1)/(2*b)-r/m, D/(4*b**2)


def lower_arc(u):
    b = (u-D/u)/2
    assert (pi*D/(4*b**2)).hi < Q('.2')
    return (pi*((2-D/2)**2 + u**2 + u**4/16 + (D/u)**2 + (D/u)**4/16)/b**2).hi


def finite_reduction():
    n=Q('90.5')
    rows=[('.70','7'),('.76','5.95'),('.84','5.15'),('.92','4.7'),
          ('1','4.4'),('1.08','4.2'),('1.16','4.05'),('1.24','3.95'),
          ('1.32','3.85'),('1.38','3.8'),('1.52','3.7'),('1.62','3.65'),
          ('1.74','3.6'),('1.86','3.55')]
    for j,(l,o) in enumerate(rows):
        l,o=Q(l),Q(o)
        s,t=Q(j,100),Q(j+1,100)
        ml,gl,cl=geometry(l)
        mr,gr,_=geometry(o*o/l)
        m=max(ml.hi,mr.hi)
        assert gl.lo>0>gr.hi
        b=Q('.5')
        assert b*b < 1-m*m*t*t-cl.hi/n**2
        # Coarse b suffices for the prefactors. Square to check the sharp exponent.
        assert b*n*log_lower(o/l)>1
        assert 4*log_lower(o/l)**2*(1-m*m*t*t-cl.hi/n**2)>max(0,Q('2.34')+lower_arc(o)*t*t-Q('20.8')*s)**2
        assert 2*m*(4+9*Q('1.02')**2/b**2) < 4000
    assert 1+A.hi*Q('.14')**2<Q('1.02')**2
    assert ex(8*n/100)>5
    for t in (Q('.14'),Q('.59')):
        assert (Q('20.8')-lower_arc(Q(3))*t)*t > Q('2.34')
    assert Q('.59')*4>Q('2.34') and 1/Q('.59')**2+A.hi<5
    assert ex(20)>10**5 and ex(Q('1.3'),True)<4
    assert 1+Q('.59')**2+3/n**2 < Q('1.17')**2
    assert 20/n+Q('2.34')<Q('2.6')
    r=(1+1/n)**16/ex(Q('2.34'))
    assert r<1
    high=8*10**50*Q('1.17')**13*Q('2.6')**2*Q('.59')*n**16/ex(Q('2.34')*n)/(1-r)
    assert Q('.59')*(n-1)<53<Q('.59')*n
    assert 1+1/Q('.59')**2+Q(3,53**2)<4
    assert Q(20,53)+4<Q('4.4')
    uv=8*10**50*2**14*Q('4.4')**2*53**16/ex(212)/(4-Q(16,53))
    ir=8*10**56*91**13*94**2*90*Q('1e-100')
    assert high+uv+ir<Q('1e-8')
    from math import ceil
    print("Broad second derivative tails in 1e-12",*[ceil(x*10**12) for x in (ir,high,uv)])
    print("Finite problem left: 0 <= ell < 90, 1e-100 <= chi <= 53, F'' error < 1e-8")


def verify():
    assert D.lo < 1-a.hi**2 < 1-a.lo**2 < D.hi
    assert 4*Q('3.14159')/d.hi > Q('20.8')
    assert 2*Q('3.14159')*(1/d.hi-1)>4
    assert ((1-d)/(3*D*a)).hi<20
    # Active width and forcing estimate.
    assert 2*A.hi < Q('1.5')**2 and (2*d.hi)/(2*(1+d.lo))**2 < Q('.5')
    assert 1/a.lo < Q('1.3') and (1+1/d.lo)/a.lo < 11
    assert Q('1.3')*Q('1.5')+11*3*Q('.43') < 17
    assert Q('.43')**3*ex(3) > Q('1.5')
    r = 1+d + I(1,2)
    assert (2*r*(r**2-A)/(r**2+A)**2).lo > Q('.05')
    assert (a/(r**2+A)*Q('.05')/3).lo > Q('.0008')
    assert Q('1.5')/a.lo < 2
    # Lower continuation checks.
    m1,g1,c1=geometry(Q(2))
    m2,g2,c2=geometry(Q('6.125'))
    assert g1.lo>0>g2.hi and max(m1.hi,m2.hi)<Q('6.5')
    assert 1-Q('.65')**2-c1.hi/Q('3.5')**2 > Q('.74')**2
    assert Q('.74')*Q('3.5')*log_lower(Q('1.75'))>1
    assert 2*Q('.74')*log_lower(Q('1.75'))-lower_arc(Q('3.5'))/100>Q('.5')
    m,g,c=geometry(Q(3))
    assert m.lo>4 and m.hi<6 and max(-g.lo,g.hi)<1
    assert Q('.51')/a.lo < Q('.64')
    for t in (Q('.1'),Q('.64')):
        assert (Q('20.8')-lower_arc(Q(3))*t)*t > 1
    assert Q('.5')*Q('.001')*(100+1+3/Q('.35')**2) < Q('.5')*a.lo**2
    assert ex(8)>2000 and 2+(1+1/d.lo)*8 < 68
    arc()
    finite_reduction()
    assert ex(38,True)<10**17
    assert ex(Q('.2'),True)*479001600*10**13 < 10**22
    assert 8*10**56*ex(Q('.2'),True)*20922789888000*10**17 < 10**88
    print("sup |F'| < 1e69 on [.79999,.99001]")


if __name__ == '__main__':
    verify()
