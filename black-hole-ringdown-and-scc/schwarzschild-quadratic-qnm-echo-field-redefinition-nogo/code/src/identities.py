"""Independent time and tortoise derivations, Laurent data, and radial plot."""
from pathlib import Path
import json
from sympy.polys.fields import field
from sympy.polys.rings import ring
from sympy import QQ, Rational as Q
F,r = field('r',QQ)
R,*J = ring('W5,W4,W3,W2,W1,p,U1,U2,U3,U4,U5',F)
j = {k:J[k+5] for k in range(-5,6)}
f = 1-2/r
def V(n):
    return 2*f*(n*n*(n+1)*r**3+3*n*n*r**2+9*n*r+9)/(r**3*(n*r+3)**2)
def poly(a,z):
    return sum(c*z**k for k,c in enumerate(a))
def rows(name):
    for i,k,a,b in data[name]:
        yield i,k,poly(a,r)/poly(b,r)
def expr(name):
    return sum(j[i]*j[k]*q for i,k,q in rows(name))
def derivative(p,kind):
    out=R.zero
    for m,c in p.terms():
        term=R.term_new(m,F.one)
        if kind=='x':
            out+=term*(f*c.diff(r))
        for idx,n in enumerate(m):
            if n:
                w=list(m)
                w[idx]-=1
                out+=R.term_new(tuple(w),c*n)*gen[idx-5,kind]
    return out

gen={(0,'x'):j[-1]-j[1],(0,'t'):j[1]+j[-1]}
for d in (-1,1):
    m=-j[0]*V(2)/4
    for k in range(1,5):
        gen[k*d,'t']=j[d*(k+1)]+m
        gen[k*d,'x']=(-j[d*(k+1)]+m)*d
        m=(derivative(m,'t')-derivative(m,'x')*d)/2
data=json.loads(Path('data/coeff.json').read_text())
assert [len(data[key]) for key in ('raw','Q','LQ','regular','scaled')]==[24,13,24,24,24]
q=expr('Q')
t,x=derivative(q,'t'),derivative(q,'x')
assert derivative(t,'x')==derivative(x,'t')
L=derivative(x,'x')-derivative(t,'t')-q*V(9)
assert L==expr('LQ') and expr('raw')-L==expr('regular')
T={(i,k):c for i,k,c in rows('regular')}
for i,k,a,b in data['scaled']:
    y=2/r
    w=sum(1-z for z in (i,k) if z<0)
    assert T[i,k]*y**w==poly(a,y)/poly(b,y)*f*y**2
    assert len(a)<=19 and len(b)<=9 and 0<b[0] and min(b)>=0 and w<=6
    D=(4+3*r)**6*(6+r)**2/poly(b,r)
    assert D.denom.degree()==0
print('PASS commuting derivatives, LQ, subtraction, scaling, degrees and denominators')
def at2(x):
    return Q(x.numer.evaluate(0,2))/Q(x.denom.evaluate(0,2))
def laurent(c):
    h=(r-2)*c
    return at2(h),at2(h.diff(r))
op={(i,k):c for i,k,c in rows('LQ')}
for i,k,c in rows('raw'):
    assert laurent(c)==laurent(op[i,k])
    assert laurent(T[i,k])==(0,0)
    if i<0<k:
        print('U W pole finite',k,-i,*laurent(c))
    else:
        assert laurent(c)==(0,0)
def profile(y):
    return sum(abs(poly(a,y)/poly(b,y)) for _,_,a,b in data['scaled'])
with open('scratch/radial.dat','w') as stream:
    for n in range(101):
        y=Q(n,100)
        t=profile(y)
        print(float(y),float(t),float(t*y*y*(1-y)),file=stream)
