"""Auxiliary algebra, a latitude example and dimensional estimates."""
import sympy as s
import math

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

l,z,u,t=s.symbols('l z u t')
k=s.symbols('k')
a=l*(l+1)-2
disc=s.factor((a-2-t)*(a+4-t)-4*a)
print('general characteristic polynomial, t=v(v-3)',disc)
require(s.expand(disc-(t-l*(l+3))*(t-(l-2)*(l+1)))==0)
for j in [l-1,l+1]:
    require(s.expand(disc.subs(t,(j+2)*(j-1)))==0)
f=z*z-2*u*z+2*u*u-1
require(s.expand((z*z-1)*f.diff(z,2)-2*u*f.diff(z)-2*f)==0)
g=6*(s.exp(t)-1-t-t*t/2)/t**3
require(s.simplify(t*g.diff(t,2)+(4-t)*g.diff(t)-g)==0)
require(s.limit(g,t,0)==1 and s.limit(t*g,t,-s.oo)==-3)
print('spectator inner',s.factor(f.subs(z,-1)),'wave coefficient',s.limit(t*g,t,-s.oo))
from cones import evaluate,Q
for v in [Q(93,100),Q(95,100),Q(97,100),Q(1)]:
    A=evaluate(v,Q(0),'em');P=evaluate(v,Q(1),'em');B=P-A
    T=(B-2*A)/(3*B)
    print('alpha',v,'pole',P,'avg',A,'equator',A-B/2,'boundary c^2',T,'theta deg',math.degrees(math.acos(math.sqrt(float(T)))))
G=6.67430e-11;c=299792458;hbar=6.62607015e-34/(2*math.pi)
eps=8.8541878188e-12;electron=9.1093837139e-31;charge=1.602176634e-19
print('Mν/d in kg to leading order',hbar*c**3/(G*.05*charge))
M0=charge*hbar*c/(math.pi*electron**2*G**1.5*math.sqrt(4*math.pi*eps))
print('M0 in kg and solar units',M0,M0/1.98847e30)
print('PASS extras')
