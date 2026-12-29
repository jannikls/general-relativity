"""Negative Z for m=8,10,12,16 on the target angular strips, by exact Galerkin bounds."""
import json
from pathlib import Path
from math import comb
from flint import fmpq as Q, fmpq_poly as P
a=P([0,1])
q=Q(9,25)
# Polynomials in u with coefficients in Q[a].
def add(*args):
    return [sum((v[i] for v in args if i<len(v)),P()) for i in range(max(map(len,args)))]
def mul(*args):
    p=[P([1])]
    for v in args:
        t=[P() for _ in range(len(p)+len(v)-1)]
        for i,b in enumerate(p):
            for j,c in enumerate(v): t[i+j]+=b*c
        p=t
    return p
def deriv(p):
    return [i*b for i,b in enumerate(p) if i]
def scale(v,r): return [r*b for b in v]
def integrate(v):
    return sum((c*Q(2,i+1) for i,c in enumerate(v) if not i%2),P())
def form(m,p,r):
    B=[P([1]),0,-1-a*a,0,a*a]
    den=q+a*a
    t=m*a*(1-a*a)
    pol=add([m*q*(1-a*a),0,a*t],scale(deriv(B),den))
    cutoff=2*t*t-den**2*(1+a*a+2*q)
    V=add([-cutoff,-8*a*t*den],scale(deriv(deriv(B)),-Q(3,2)*den**2))
    pr=mul(p,r)
    return integrate(add(scale(mul(B,deriv(mul(B,p)),deriv(mul(B,r))),den**2),
                         mul(pr,B,pol,pol),mul(pr,B,B,V)))
def positive(p,x,y):
    p=p(P([x,y-x]))
    n=p.degree()
    return n>=0 and all(sum(p[i]*Q(comb(k,i),comb(n,i)) for i in range(k+1))>0 for k in range(n+1))
def passes(m,ps,x,y):
    b=form(m,ps[0],ps[0])
    if not positive(-b,x,y): return False
    if len(ps)==2:
        c=form(m,ps[1],ps[1])
        d=form(m,*ps)
        if not positive(b*c-d*d,x,y):return False
    return True
strips=((8,1,36,90),(10,1,36,90),(12,2,36,76),(12,1,76,90),(16,2,36,82),(16,1,82,90))
f=Path(__file__).with_name('vectors.json')
data=iter(json.loads(f.read_text()))
for m,k,x,y in strips:
    start=Q(x,100)
    n=0
    while start<Q(y,100):
        l,t,u,ps=next(data)
        if not (l==m and len(ps)==k and Q(t)==start<Q(u)<=Q(y,100) and passes(m,ps,start,Q(u))):raise ArithmeticError(m,t,u)
        start=Q(u)
        n+=1
    print('PASS Z<0 on %d/100..%d/100 for m=%d, 0<=j<%d, %d Bernstein cells'%(x,y,m,k,n))
if next(data,None)!=None:raise ArithmeticError('trailing')
