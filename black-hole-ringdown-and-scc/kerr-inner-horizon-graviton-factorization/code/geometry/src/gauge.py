"""Exact radial pullback, evaluated at equatorial events. No upstream code."""
from fractions import Fraction as Q
import sys
wrong='--undisplaced' in sys.argv
for a,d in [(Q(4,5),Q(3,5)),(Q(3,5),Q(4,5)),(Q(24,25),Q(7,25))]:
    r=1-d; Om=a/(2*r); k=d/(2*r)
    assert r*r-2*r+a*a==0 and a*a+d*d==1
    # Ingoing Kerr at the equator. For r -> r + eps sin(v), tangent
    # to the correctly embedded generator has radial velocity -eps cos(v).
    for sn,cs in [(0,1),(Q(3,5),Q(4,5)),(Q(12,13),-Q(5,13))]:
        assert sn**2+cs**2==1
        e=Q(1,37)
        R=(r-e*sn)+e*sn;vel=-e*cs+e*cs
        vv=2/R-1;vr=1;vp=-2*a/R;rp=-a
        A=R*R;B=A+a*a+2*a*a/R
        assert vv+2*vel*vr+2*Om*(vp+vel*rp)+B*Om**2==0
        assert vp+vel*rp+Om*B==0
        def rates(speed):
            u,v=speed*R/A,speed*(R-a*a/R**2)/B
            return u+v,(u-v)**2/2
        th,S=rates(cs);true=rates(cs if wrong else vel/e)
        print('a',a,'sin',sn,'cos',cs,'true',*true,'naive_theta',th,'naive_sq',S,'V2_naive',S/k**2)
        assert S>0 and true==(0,0),'shear on moved surface must vanish'
        if a==Q(4,5) and cs==1:assert S==Q(289,50)
