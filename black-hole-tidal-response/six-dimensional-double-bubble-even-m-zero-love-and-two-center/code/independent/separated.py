"""Use the printed witnesses as data. Apply the original Schrödinger operators via covariant derivatives."""
from field4 import *
from pathlib import Path
import re,sympy as sp
from math import prod
if not __debug__:raise SystemExit(2)
t,s,a,b,q=variables('t','s','a','b','q')
D=t-s
ds=Path('sectors/logs')
def parse(txt):
    P=R()
    for part in re.findall('[+-]?[^+-]+',txt.replace(' ','')):
        u=R(-1 if part.startswith('-') else 1)
        for f in part.lstrip('+-').split('*'):
            sym,_,n=f.partition('^')
            u*=dict(t=t,s=s,a=a,b=b,q=q)[sym]**int(n or 1) if sym.isalpha() else Q(sym)
        P+=u
    return P
def side(X,i,e,weights,v,p,h):
    drift=sum(w/(2*(X-z)) for z,w in zip(e,weights))
    potential=sum(c/(2*(X-z)) for z,c in zip(e,v))
    der=lambda f:f.diff(i)+drift*f
    P=prod(X-z for z in e)
    return der(P*der(p))+((1-h)*X-P*potential**2)*p
def defect(e,d,f,v,p,h):return side(t,0,e,d,v,p,h)-side(s,1,e,f,v,p,h)
charges={'lapse':(0,0,0),'B':(1,0,-1),'E1':(0,1,-1),'E2':(1,-1,0),'ax':(1,-2,1),'K1':(1,1,-2),'K2':(-2,1,1)}
e=[a,R(),-b]
for row in (ds/'seeds.log').read_text().splitlines():
    if 'sigma' in row:name=row.split()[0]
    if not row.startswith('N = '):continue
    v=charges[name];d=list(map(abs,v));l=sum(d)//2
    P=parse(row[4:])
    assert P.b==R(1).a and P.a==P.a.compose(s.a,t.a,a.a,b.a,q.a)
    H=P/D**(4*l+1)
    target=q*prod((q-i*i)**2 for i in range(1,l+1)) if l else -q
    assert not defect(e,d,d,v,H,q)-target
    zero=R().a;o=R(1).a
    assert not P.a.compose(o,o,zero,zero,q.a)-[1,-24,-40320][l]
    if l:assert P.a.compose(t.a,s.a,a.a,b.a,l*l*o).degrees()[0]<4*l
    if l==2:
        x,y=[z for z,w in zip(e,d) if w==1]
        assert not defect(e,d,d,v,((t-x)*(s-y)+(s-x)*(t-y))/D**5,1)
    print(name,'identity, leading and flip exact')
# Separate u=1/t and v=-1/s. Keep the angular polynomial, project after multiplication.
C=sp.Symbol('C')
u=(1+C)/2;z=(1-C)/2
def project(P,d,f):
    h={}
    for (i,j,*_),c in P.a.terms():
        r=4-i-sum(d)//2; l=4-j-sum(f)//2
        assert min(r,l)>=0 and r+l>=3
        h[r+l-4]=h.get(r+l-4,0)+sp.Rational(str(c))*(-1)**j*u**r*z**l
    for v0,exps in [(u,d),(-z,f)]:
        for x,w in zip([1,0,-1],exps):
            g={}
            for power0,H in h.items():
                for j in range(3-power0):g[power0+j]=g.get(power0+j,0)+H*sp.binomial(sp.Rational(w,2),j)*(-x*v0)**j
            h=g
    def coeff(i,l):
        p=sp.Poly(sp.expand(h.get(i,0))*sp.legendre(l,C),C)
        return sum(a*(2*l+1)/(k+1) for (k,),a in p.terms() if k%2==0)
    return sp.Matrix([coeff(0,0),coeff(-1,1),coeff(1,0),coeff(2,1)])
for row in (ds/'axis.log').read_text().splitlines():
    if 'raw Legendre' in row:
        name=row.split()[0]
        v=charges[name]
        h=list(map(abs,v))
        d=[h[0],-h[1],-h[2]];f=[-h[0],-h[1],h[2]]
        cols=[]
    if not row.startswith(('N 0 ','N 1 ')):continue
    P=parse(row[4:])
    assert not defect([1,0,-1],d,f,v,P/D**5,0)
    cols.append(project(P,d,f))
    if len(cols)==2:
        M=sp.Matrix.hstack(*cols)
        K=M[2:,:]*M[:2,:].inv()
        val=K.det()/K[0,0]
        print(name,K,val)
        assert val=={'ax':-sp.S.Half,'K1':sp.Rational(2,3),'K2':sp.Rational(2,3)}.get(name,0)
