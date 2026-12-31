"""Small rational differential algebra for the independent reconstructions."""
from flint import fmpq_mpoly_ctx, fmpq, fmpq_mat
from itertools import combinations, product, combinations_with_replacement
from math import prod
from functools import cached_property
I=range(4)
pairs=list(combinations(I,2))
def setup(names):
 global ctx,one
 ctx=fmpq_mpoly_ctx.get(tuple(names.split()),'lex')
 one=ctx.constant(1)
 return list(map(F,ctx.gens()))
def asF(f):return f if isinstance(f,F) else F(ctx.constant(f))
class F:
 def __init__(self,a,b=None):
    if b is None: b=one
    if not b: raise ZeroDivisionError()
    if not a:b=one
    elif b!=one:
        g=a.gcd(b)
        a,b=a//g,b//g
        c=b.leading_coefficient()
        a,b=a*(1/c),b*(1/c)
    self.a,self.b=a,b
 def __repr__(self):return f'({self.a})/({self.b})'
 def __bool__(self):return bool(self.a)
 def __neg__(self):return F(-self.a,self.b)
 def __add__(self,z):
    z=asF(z)
    if not self:return z
    if not z:return self
    if z.b==self.b:return F(self.a+z.a,self.b)
    return F(self.a*z.b+self.b*z.a,self.b*z.b)
 __radd__=__add__
 def __sub__(self,z):return self+(-z)
 def __rsub__(self,z):return -self+z
 def __mul__(self,z):
    z=asF(z)
    return F(self.a*z.a,self.b*z.b)
 __rmul__=__mul__
 def __truediv__(self,z):
    z=asF(z)
    return F(self.a*z.b,self.b*z.a)
 def __rtruediv__(self,z):return asF(z)/self
 def __pow__(self,n):
    if n<0:return F(self.b**(-n),self.a**(-n))
    return F(self.a**n,self.b**n)
 def part(self,i):return F(self.a.derivative(i)*self.b-self.a*self.b.derivative(i),self.b**2)
 def ev(self,vals):return self.a(*vals)/self.b(*vals)
 def sub(self,vals):
    def evalpoly(p):
        return sum((prod([vals[t]**int(d) for t,d in enumerate(e) if d],start=asF(c)) for e,c in p.to_dict().items()),asF(0))
    return evalpoly(self.a)/evalpoly(self.b)
 def diff(self,vals):
    out=asF(0)
    for i,v in enumerate(vals):
        if v:
            c=self.part(i)
            if c:out+=c*v
    return out
def substitute_linear(f,sol,G):
 # sol[i] is the value of G[i], with the pivot absent
 return f+sum(f.part(i)*(v-G[i]) for i,v in sol.items() if f.part(i))
def reduce_rows(eqs,G,indices,restrict=False):
 rows=[z for z in eqs if z]
 sol={}
 for i in indices:
    candidates=[]
    for j,f in enumerate(rows):
        if not f.a.derivative(i):continue
        d=f.part(i)
        if restrict and any(d.a.degrees()[2:]):continue
        candidates.append((len(d.a)+len(d.b),len(f.a),j))
    if not candidates:continue
    j=min(candidates)[2]
    r=rows.pop(j)
    d=r.part(i)
    print('pivot',i,d)
    r=r/d
    assert not r.part(i)-1
    sol={k:z-z.part(i)*r for k,z in sol.items()}
    sol[i]=G[i]-r
    rows=[z-z.part(i)*r for z in rows]
    rows=list(filter(bool,rows))
 return sol,rows
