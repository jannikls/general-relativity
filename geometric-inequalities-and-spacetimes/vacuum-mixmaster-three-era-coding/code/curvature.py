"""Outer rational boxes for the complex Weyl traces at all era starts."""
from fractions import Fraction as Q
import json
from itertools import product
from pathlib import Path
from symmetry import F

class Interval:
    def __init__(self,l,r=None):
        self.l=Q(l)
        self.r=self.l if r is None else Q(r)
        assert self.l<=self.r
    def __neg__(self):return Interval(-self.r,-self.l)
    def __add__(self,o):
        if not isinstance(o,Interval):o=Interval(o)
        return Interval(self.l+o.l,self.r+o.r)
    __radd__=__add__
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return (-self)+o
    def __mul__(self,o):
        if not isinstance(o,Interval):o=Interval(o)
        values=[x*y for x,y in product([self.l,self.r],[o.l,o.r])]
        return Interval(min(values),max(values))
    __rmul__=__mul__
    def __truediv__(self,o):
        if not isinstance(o,Interval):o=Interval(o)
        assert o.l>0
        return self*Interval(1/o.r,1/o.l)

def cmul(u,v):
    a,b=u
    c,d=v
    return a*c-b*d,a*d+b*c

def csq(u):return cmul(u,u)

def read(p,n):
    spec=[]
    for i,x in enumerate(p):
        j,k=(i+1)%3,(i+2)%3
        r=(n[i]*n[i]-(n[j]-n[k])*(n[j]-n[k]))/2
        b=(n[i]*(3*x-1)+(n[j]-n[k])*(p[k]-p[j]))/2
        spec.append((r+x*(1-x),b))
    err=Interval(-1,1)*Q(1,10**18)
    def trace(terms):return tuple(sum(comp)+err for comp in zip(*terms))
    I=trace([csq(z) for z in spec])
    J=trace([cmul(z,csq(z)) for z in spec])
    assert I[0].l>Q(13,100)
    a,b=csq(J)
    c,d=cmul(I,csq(I))
    return Q(-8,9)*(a*c+b*d)/(c*c+d*d)

def check():
    data=json.loads((Path(__file__).parent/'cert/ledger.json').read_text())[0][2]
    enclosures={'1':[],'2':[]}
    for w,_,legs,_,_ in data:
        u=Q(3,2)
        for t in reversed(w):u=int(t)+1/u
        p=[Interval(*F(Q(1,3),v/(1+u+u*u)-Q(1,3)).interval()) for v in [-u,1+u,u*(1+u)]]
        for j,count in enumerate([0,int(w[0]),sum(map(int,w[:2]))]):
            if count:
                p=[Interval(a-10,a+11)*Q(1,10**8) for a in legs[count-1][-3:]]
                n=[Interval(0,Q(4001,10**6))]*3
            else:n=[Interval(Q(1,128))]*3
            enclosures[w[j]].append(read(p,n))
    for k,vals in enclosures.items():
        print('digit',k,len(vals),float(min(v.l for v in vals)),float(max(v.r for v in vals)))
    assert all(v.r<Q(-118,1000) for v in enclosures['1'])
    assert all(v.l>Q(-92,1000) for v in enclosures['2'])
    assert all(len(v)==12 for v in enclosures.values())
    print('PASS 24 Weyl scalar intervals, gap > 0.026')
    return enclosures

if __name__=='__main__':check()
