"""Existence of three 2:5 Kerr tori. Python standard library only.
Finite decimals are exact. Square-root bounds are integer multiples
of 10^-24. No plotting, external root finder, floating-point math or data files.
"""
if not __debug__: raise RuntimeError("Run without -O")
from fractions import Fraction as F
from math import isqrt
a,E,L = map(F,('.998','.889','1.867893'))
w=1-E*E
A=a*a*w
def R(r,Q):
    return ((r*r+a*a)*E-a*L)**2-(r*r-2*r+a*a)*(r*r+(L-a*E)**2+Q)
# Disjoint brackets, highest root first. R at each endpoint is affine
# in Q. Thus all four roots stay simple across the entire closed range.
pairs=[(7,8),('1.15','1.25'),('1.064','1.08'),('0','.1')]
boxes=[tuple(map(F,b)) for b in pairs]
left,p,q0,right=map(F,('.005','.04','.12','.17'))
scale=10**24
def sqrt_bounds(v):
    assert v>=0
    k=isqrt(v.numerator*scale**2//v.denominator)
    return F(k,scale),F(k+1,scale)
def refine(bounds,Q):
    l,h=bounds
    for _ in range(40):
        m=(l+h)/2
        if R(l,Q)*R(m,Q)>0:l=m
        else:h=m
    return l,h
def agm(x,y):
    # x,y are squared arguments. The limiting mean is trapped
    # between geometric and arithmetic iterates.
    assert 0<y<=x
    a,b=sqrt_bounds(x)[1],sqrt_bounds(y)[0]
    # Starting with one upper and one lower bound is not enough.
    # Run both monotone endpoint problems.
    u,v=a,sqrt_bounds(y)[1]
    p,q=sqrt_bounds(x)[0],b
    for _ in range(5):
        u,v=(u+v)/2,sqrt_bounds(u*v)[1]
        p,q=(p+q)/2,sqrt_bounds(p*q)[0]
    return min(p,q),max(u,v)
def nu(Q):
    (l1,h1),(l2,h2),(l3,h3),(l4,h4)=[refine(b,Q) for b in boxes]
    x0=w*(l1-h3)*(l2-h4);x1=w*(h1-l3)*(h2-l4)
    y0=w*(l1-h4)*(l2-h3);y1=w*(h1-l4)*(h2-l3)
    J=L*L+A+Q
    t0,t1=sqrt_bounds(J*J-4*A*Q)
    lo=agm(x0,y0)[0]/agm((J+t1)/2,t1)[1]
    hi=agm(x1,y1)[1]/agm((J+t0)/2,t0)[0]
    return lo,hi
if __name__=='__main__':
    assert L>a*E
    print("labels",a,E,L,"boxes",boxes,"bisections 40 AGM 5 scale",scale)
    for l,h in boxes:
        assert R(l,left)*R(l,right)>0 and R(h,left)*R(h,right)>0
        assert R(l,left)*R(h,left)<0
    rp=1+sqrt_bounds(1-a*a)[1]
    assert boxes[2][0]>rp and (boxes[1][0]**2+a*a)*E>a*L
    for q,sign in [(left,-1),(p,1),(q0,-1),(right,1)]:
        lo,hi=nu(q)
        assert lo<=hi and (5*lo>2 if sign>0 else 5*hi<2)
        n=10**11
        print(str(q),str(lo*n//1)+'/'+str(n),str(-((-hi*n)//1))+'/'+str(n))
