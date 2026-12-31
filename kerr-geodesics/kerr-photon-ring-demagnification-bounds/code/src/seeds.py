"""Generate untrusted starting points. Arb checks all sign conditions."""
from mpmath import mp
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ellipk
from pathlib import Path
import math
mp.dps=190
r=mp.mpf('2.7')
D=8*r**3/(27*(r*r-1))
s=r*r*(3-r)/(r+1)
def ie(x,l):
    N=(x-l)**3*(x-2+3*l)
    return N/(N+2*x**3-l*x*x)
r1,l=mp.findroot(lambda x,l:(2*ie(x,l)-x*mp.diff(lambda z:ie(z,l),x),x*x/27/D-ie(x,l)),(2.82,.05))
seeds=[mp.nstr(l,175)]
ts=[mp.findroot(lambda t:1/((1+2*t)**2*(1-t))-D,.02)]
for m in [4,5]:ts.append(mp.findroot(lambda t:1/(1+t)**m/(1-2*t)-D,.03))
params=[0,s,ts[0]*9/(1+2*ts[0])**2,ts[1]*27/2/(1+ts[1])**6,ts[2]*9/(1+ts[2])**5,l]
for i,p in enumerate(map(float,params)):
    def A(y):
        if i==2:return 1-2*y+p*y*y
        if i==3:return 1-2*y/(1+2*p*y**3)
        if i==4:return 1-2*y/(1+p*y*y)**1.5
        if i==5:
            n=(1-p*y)**3*(1-(2-3*p)*y)
            return n/(n+2*y-p*y*y)
        return 1-2*y
    s=p if i==1 else 0
    bc=math.sqrt(27 if i==0 else float(27*D))
    for n in [1,2]:
        for radius in [2.16,2.4,2.45,2.6]:
            def F(b):
                f=lambda y:b/math.sqrt((1+s*y*y)**2-(A(y)+s*y*y)*y*y*b*b)
                return quad(f,0,1/radius,epsabs=2e-12,epsrel=5e-12,limit=250)[0]-(2*n+1)*ellipk(s/b**2)
            v=brentq(F,bc*.75,bc*(1-1.e-7),xtol=2e-15)
            seeds.append(format(v,'.16f'))
Path('src/seeds.tsv').write_text('\n'.join(seeds)+'\n')
def equations(x,u,h):
    def f(t):
        n=(t-u)**3*(t-h)
        return n/(n+2*t**3-u*t*t)
    return 2*f(x)-x*mp.diff(f,x),x*x/(27*f(x))-D,f(x)-x*x*mp.diff(f,x,2)/2-U
q=(r*r+3)/(2*(r*r-3))
v=mp.sqrt((4*q*q-1)/3)
U=8*mp.ellipk((q-v)/(q+v))**2/((q+v)*mp.pi**2)
X=mp.findroot(equations,(2.774,.1345,1.7687))
B=mp.inverse(mp.jacobian(equations,X))
seeds=[mp.nstr(x,176) for x in X]+[mp.nstr(x,38) for x in B]
u,h=map(float,[X[1],X[2]])
def A(y):
    n=(1-u*y)**3*(1-h*y)
    return n/(n+2*y-u*y*y)
for n in [1,2]:
    for radius in [2.16,2.4,2.45,2.6]:
        seeds.append(format(brentq(F,bc*.75,bc*(1-1.e-7),xtol=2e-15),'.16f'))
with Path('src/seeds.tsv').open('a') as f:f.write('\n'.join(seeds)+'\n')
# Two more upper radii on the twin. These test equality of both widths
# after allowing the source endpoints to move.
with Path('src/seeds.tsv').open('a') as f:
    for radius in [2.376,2.648]:
        for n in [1,2]:
            f.write(format(brentq(F,bc*.75,bc*(1-1.e-7),xtol=2e-15),'.16f')+'\n')
