"""Numerical thresholds for the two-variable energy test in DATA.md."""
from fractions import Fraction as Q
from math import ceil, isqrt

def verify():
    # pi/4 = atan(1/2)+atan(1/3), with alternating tails.
    def atan(k, count):
        return sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(count))
    lo,hi=(4*(atan(2,n)+atan(3,n)) for n in (24,25))
    assert Q("3.1415926") < lo < hi < Q("3.1415927")
    d=Q(isqrt(19*10**38),10**20)
    assert d*d<Q('.19')<(d+Q('1e-20'))**2
    ell=2*(1-d)/999
    factor=8*hi*ell**2*Q(13,12)**3/Q('.000195634794739046')
    assert factor < Q('.208323')
    # Costs after multiplying by epsilon.
    for cost,budget in [(560,Q('117.2502')),(1200,Q('250.98'))]:
        assert factor*cost<budget
        print('Conditional data test',cost,'gives product <=',ceil(factor*cost*10**6),'/ 1e6')
    # Kernel for central evaluation on [-1/2,1/2].
    assert 2*Q(1,2)**3/3==Q(1,12)
    # Metric/source growth example in the text, exp(1/2) < 5/3 by
    # a geometric bound on the positive series from the quadratic term.
    assert 1+Q(1,2)+Q(1,8)/(1-Q(1,6)) < Q(5,3)
    assert Q(5,3)**2*400+Q(5,3)*20+20 < 1200
    assert Q(5,3)**2*180+Q(5,3)*20+20 < 560

if __name__=='__main__':
    verify()
