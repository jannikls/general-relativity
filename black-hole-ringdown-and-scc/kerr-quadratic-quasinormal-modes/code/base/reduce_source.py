"""Exact clearing of Kinnersley denominators in the on-shell jet ring."""
__author__ = "Jannik Schilling"
from flint import fmpz_mpoly_ctx
from qqnm_covariant import names,program,raw,metric,source
from functools import cache
from collections import Counter

ctx=fmpz_mpoly_ctx.get(tuple('u r A W E x R Rp S St H Ht'.split()))
vs=ctx.gens()
u,r,A,W,E,x,*jets=vs
unit=ctx.constant(1)
rel=u*u+x*x-1
factors=(unit*2,r*r-2*r-A*A,r+A*x,r-A*x,1-x*x)
zero=(0,)*len(factors)
@cache
def expand(powers):
    p=unit
    for f,k in zip(factors,powers):
        if k: p=p*f**k
    return p

def clean(p,e):
    if not p: return p,zero
    if p.degrees()[0]>1: p=p%rel
    if not p: return p,zero
    e=list(e)
    for i,f in enumerate(factors):
        while e[i]>0:
            q,rem=divmod(p,f)
            if rem: break
            p=q
            e[i]-=1
    return p,tuple(e)

def denominator(b):
    p,e=b
    if e!=zero: raise ValueError(e)
    v=unit
    if p.degrees()[0]==1:
        v=u
        p=p*u%rel
    e=[]
    for f in factors:
        n=0
        while True:
            q,t=divmod(p,f)
            if t: break
            p=q
            n+=1
        e.append(n)
    if p!=1: raise ValueError(p)
    return v,tuple(e)

def reduce_all(out,constants=None):
    lines,ends=program(out)
    refs=Counter(ends+[v for _,a,_,b in lines for v in (a,b)])
    env={str(v):(v,zero) for v in vs}
    for name,value in (constants or {}).items(): env[name]=(unit*value,zero)
    env['half']=(unit,(1,0,0,0,0))
    def take(name):
        if name not in env: return (unit*int(name),zero)
        refs[name]-=1
        return env[name] if refs[name] else env.pop(name)
    for key,a,op,b in lines:
        v,i=take(a)
        w,j=take(b)
        if op=='/':
            if v!=1 or i!=zero: raise ValueError(a)
            val=denominator((w,j))
        elif op=='*':
            val=clean(v*w,tuple(p+q for p,q in zip(i,j)))
        else:
            den=tuple(map(max,i,j))
            def mult(k): return expand(tuple(p-q for p,q in zip(den,k)))
            val=clean(v*mult(i)+w*mult(j),den)
        env[key]=val
    return [take(v) for v in ends]

def prove():
    for mirror in (False,True):
        vals=reduce_all(raw(metric(mirror),True))
        if len(vals)!=10 or any(p for p,_ in vals): raise ValueError('linearized vacuum')
        print('exact Ric1 zero, 10/10, mirror =',mirror,flush=True)
if __name__=='__main__':
    prove()
    for b in (False,True):
        p,e=reduce_all([source(b)])[0]
        print(len(p),e,p.degrees(),flush=True)
