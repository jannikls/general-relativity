"""Exact controls and two Arb evaluations of the sum of row maxima."""
import json
from fractions import Fraction as Q
from math import comb
from flint import arb, fmpq, ctx

def controls(a, n):
    return [sum((Q(c*comb(i,j),comb(n,j)) for j,c in enumerate(a[:i+1])),Q(0))
            for i in range(n+1)]

def split(a):
    left, right = [], []
    while a:
        left.append(a[0])
        right.append(a[-1])
        a = [(x+y)/2 for x,y in zip(a,a[1:])]
    return left,right[::-1]

def cells(a,b,depth=6):
    if depth:
        for x,y in zip(split(a),split(b)):
            yield from cells(x,y,depth-1)
    else:
        yield a,b

def ball(x):
    return arb(fmpq(x.numerator,x.denominator))

rows = json.load(open('data/coeff.json'))['scaled']
assert len(rows)==len(set((i,j) for i,j,_,_ in rows))==24
total = Q(0)
ratios = []
for i,j,p,q in rows:
    n=max(len(p),len(q))-1
    pairs=[(abs(x),y) for P,D in cells(controls(p,n),controls(q,n))
           for x,y in zip(P,D)]
    assert min(y for x,y in pairs)>0
    peak=max(x/y for x,y in pairs)
    total+=peak
    ratios.append(pairs)
    print(i,j,len(p)-1,len(q)-1,Q(sum(p),sum(q)),peak,format(float(peak),'.12f'))
print('exact total',total)
lower,upper=Q('27.1587499757416'),Q('27.1587499757417')
assert lower < total < upper < Q('27.15875') < Q('27.235')
for ctx.prec in (256,512):
    t=arb(0)
    for pairs in ratios:
        m=arb(0)
        for x,y in pairs:
            m=m.max(ball(x)/ball(y))
        t+=m
    assert t.overlaps(ball(total)) and ball(lower)<t<ball(upper)
    print(ctx.prec,'bits PASS',t.str(24))
