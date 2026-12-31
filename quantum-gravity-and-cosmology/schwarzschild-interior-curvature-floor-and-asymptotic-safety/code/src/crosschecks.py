"""Rational endpoint checks independent of Arb. Inputs are dictionaries of dyadic pairs."""
from fractions import Fraction as Q

def overlap(x,y):
    assert max(x[0],y[0])<=min(x[1],y[1]),(x,y)

def zero(d,key,f):
    l,r=d[key]
    assert f(l)<=0<=f(r),key

def rational_checks(d,horizon):
    if horizon:
        for i in ('S1.','S2.'):
            a,b=d[i+'rho']
            assert Q(18,13)+Q(132,256)<a<=b<Q(18,13)+Q(133,256)
            l,h=d[i+'t']
            j,k=d[i+'qroot']
            assert l<=h<0<j<=k
            overlap(d[i+'m2'],((l/j-b)/3,(h/k-a)/3))
            overlap(d[i+'S_unit'],(-16*h,-16*l))
            overlap(d[i+'S_dS'],(-192*h/b,-192*l/a))
            overlap(d[i+'S_Nariai'],(-64*h/b,-64*l/a))
            w,z=d[i+'dS_dw_unit']
            overlap(d[i+'w_zero_unit'],(16*l/w,16*h/z))
        return
    l,r=d['U']
    lo,hi=d['Kmin']
    overlap((lo,hi),(96/r**2,96/l**2))
    a,b=d['Rmin']
    overlap((lo,hi),(a**6,b**6))
    overlap(d['Kboost'],(lo/48,hi/48))
    zero(d,'sectionalU',lambda y:y*y+12*y-4)
    zero(d,'RSch',lambda y:y**6-48)
    zero(d,'CH.C',lambda y:y**2-Q('2462.4'))
    overlap(d['CH.D'],(Q('1216.5'),Q('1216.5')))
    a,b=d['unitResponse']
    C,D=d['CH.C']
    assert D*a*a+Q('1216.5')*a**3<1<C*b*b+Q('1216.5')*b**3
    zero(d,'coexist.u',lambda u:5*u**3+5*u*u+5*u-3)
    a,b=d['coexist.u']
    overlap(d['coexist.f'],(1-b**4,1-a**4))
    overlap(d['coexist.lambda'],(8*a*(1-b**4)/3,8*b*(1-a**4)/3))
    for mass in (4,8,16,64,256,1024):
        delta=Q(1,4*mass**2)
        for tag,c in [('FL',Q(0)),('BR',Q(9,4))]:
            n=f'{tag}.{mass}.'
            zero(d,n+'x',lambda x:x*x*(x-1)+delta*(x+c))
            a,b=d[n+'x']
            p=lambda x:3-3*x-delta/x
            overlap(d[n+'p'],(p(b),p(a)))
            l,r=d[n+'p']
            overlap(d[n+'Tnorm'],((1-r)/b,(1-l)/a))
            overlap(d[n+'law'],((-c*delta/a**2-r)/2,(-c*delta/b**2-l)/2))
            if not c:overlap(d[n+'innerS_over_pi'],(1/b,1/a))
