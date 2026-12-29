"""Fresh rational sign test via the positive series for 2 K(m)/pi.
No project files or libraries. All comparisons (including termination) exact.
"""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")

a=F('0.998')
scale=10**36
def sq(x,upper):
    assert x>0
    return F(isqrt((x*scale**2)//1)+int(upper),scale)

def elliptic(m,upper):
    # recurrence c_j/c_(j-1)=(1-1/(2j))^2, c_0=1
    assert 0<=m<F('0.93')
    term=total=scale
    for j in range(1,901):
        v=term*(2*j-1)**2*m.numerator
        d=4*j*j*m.denominator
        term=-(-v//d) if upper else v//d
        total+=term
    # tail <= last retained term times m/(1-m)
    return F(total,scale)+(F(term,scale)*m/(1-m) if upper else 0)

def R(E,L,q,r):
    return -(1-E**2)*r**4+2*r**3-(a*a*(1-E**2)+L*L+q)*r*r+2*(q+(L-a*E)**2)*r-a*a*q

def bound(E,L,q,points):
    w=1-E*E
    A=a*a*w
    J=A+L*L+q
    roots=[]
    for lo,hi in zip(points,points[1:]):
        sign=R(E,L,q,lo)
        assert sign*R(E,L,q,hi)<0
        for _ in range(120):
            mid=(lo+hi)/2
            if sign*R(E,L,q,mid)>0:lo=mid
            else:hi=mid
        roots.append((lo,hi))
    v,u,s,r=roots
    assert u[0]>1+sq(1-a*a,True) and E*(s[0]**2+a*a)>a*L and L>a*E
    # nu=sqrt(X/h) K(m_theta)/K(m_r), m_r=B/X
    def side(high):
        X=w*(r[high]-u[not high])*(s[high]-v[not high])
        B=w*(r[not high]-s[high])*(u[not high]-v[high])
        h=(J+sq(J*J-4*A*q,not high))/2
        return sq(X/h,high)*elliptic(A*q/h**2,high)/elliptic(B/X,not high)
    return side(False),side(True)

E,L=F('.889'),F('1.867893')
points=list(map(F,['0','.25','1.11','2','9']))
# Disjoint brackets across a larger closed range than the three narrow pairs
for r,sgn in zip(points,[-1,1,-1,1,-1]):
    assert all(sgn*R(E,L,q,r)>0 for q in (F('.01'),F('.165')))
assert 1+sq(1-a*a,True)<points[2] and E*(points[2]**2+a*a)>a*L and L>a*E
for center,orient in zip(['.0161785003011532','.0606079417702757','.1579705003058784'],[1,-1,1]):
    for side in (-1,1):
        q=F(center)+side*F('1e-14')
        lo,hi=bound(E,L,q,points)
        assert 0<hi-lo<F('1e-26')
        sign=side*orient
        assert min(sign*(t-F(2,5)) for t in (lo,hi))>F('1e-18')
        print('Q times 10^16',int(q*10**16),'10^22(nu-2/5) enclosed by',
              (lo-F(2,5))*10**22//1,-((F(2,5)-hi)*10**22//1))

# Second problem. Isolate a maximum of Q(r) by its derivative numerator.
E,L=F('.792'),F('1.74')
w=1-E*E
A=a*a*w
def delta(r):return r*r-2*r+a*a
def P(r):return E*(r*r+a*a)-a*L
def derivative_num(r):
    return 4*E*r*P(r)*delta(r)-2*(r-1)*P(r)**2-2*r*delta(r)**2
l,h=F('2.12'),F('2.14')
assert derivative_num(l)>0>derivative_num(h)
for _ in range(120):
    m=(l+h)/2
    if derivative_num(m)>0:l=m
    else:h=m
assert 0<P(l)<P(h) and 0<delta(l)<delta(h)
b=P(l)**2/delta(h)-h*h-(L-a*E)**2
c=P(h)**2/delta(l)-l*l-(L-a*E)**2
assert F('.05974997760766')<b<c<F('.05974997760767')
q=F('.01')
assert 1+sq(1-a*a,True)<F('1.07') and P(F('1.07'))<0<P(F('1.8')) and L>a*E
assert F('1.8')<l<h<3
for r in (0,F('1.8'),3):
    assert R(E,L,q,r)<0 and R(E,L,c,r)<0
j=A+L*L+b
assert 6*w*l*l-6*h+j>0
alpha=6*w*h*h-6*l+A+L*L+c
H=(j+sq(j**2-4*A*c,False))/2
limit_hi=sq(alpha/H,True)*elliptic(A*c/H**2,True)
lo,hi=bound(E,L,q,list(map(F,['0','.5','1.8','2.1','3'])))
assert lo>F('.4918912327')>F('.4908580523')>limit_hi
print('Brink interior > .4918912327 and spherical limit < .4908580523')
