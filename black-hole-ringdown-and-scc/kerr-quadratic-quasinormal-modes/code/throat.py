"""Leading near-zone source from the two exact integer tables."""
from flint import fmpz_mpoly_ctx
from math import comb
from fractions import Fraction
from functools import cache
from pathlib import Path
import gzip,platform
ctx=fmpz_mpoly_ctx.get(('i','y','p','E','x','u','v','q','t'))
I,y,P,E,x,*pol=ctx.gens()
unit=ctx.constant(1)
def mod(v):return v%(I**2+1)
# A = i sqrt(1-b^2), W = i(1-bP/2), r = 1+by, through degree eight
@cache
def factors(r,a,m,j):
    terms=[]
    for h in range(min(r,6+j)+1):
        for v in range(min(m,6+j-h)+1):
            c=Fraction(comb(r,h)*comb(m,v)*(-1)**v,2**v)
            for l in range((6+j-h-v)//2+1):
                if c:
                    t=c*2**20
                    if t.denominator!=1: raise ArithmeticError('scale')
                    terms.append((h+v+2*l,(a+m)%2,h,v,int(t)*(-1)**((a+m)//2)))
                c=c*Fraction(2*l-a,2*(l+1))
    return terms
def leading(name):
    from collections import defaultdict
    coeffs=defaultdict(int)
    with open(name,'rt') as f:
        for line in f:
            j,k,d,r,xp,*co=map(int,line.split())
            indices=tuple(int(j==l)+int(k==l) for l in range(4))
            for a,w,e,n in zip(*[iter(co)]*4):
                for b,s,h,v,t in factors(r,a,w,d):
                    coeffs[(b-d,d,s,h,v,e,xp,*indices)]+=n*t
    data=[{} for _ in range(3)]
    for (order,d,*key),c in coeffs.items():
        if not c:continue
        if order!=6:raise ArithmeticError(('lower power',order,d,key,c))
        data[d][tuple(key)]=c
    return [ctx.from_dict(row) for row in data]
def test():
    # alpha+beta=-2+iP. The lowest pole model has E=5-P^2+iP.
    for name in ['direct.txt','mixed.txt']:
        f=leading(name)
        print(name,'b^6 terms by derivative count',list(map(len,f)),flush=True)
        D=y*y-1
        L=(-2+I*P)*y-2-2*I
        H=mod(sum(f[d]*L**d*D**(2-d) for d in range(3)))
        coeff=mod(H.compose(I,y,P,5-P**2+I*P,x,*pol))
        den=(y-1)**6*D**2
        q,rem=divmod(coeff,den)
        print('pole model',len(q),len(rem),'degree',coeff.degrees(),flush=True)
        if rem or not q or q.degrees()[1]!=0:raise ArithmeticError('leading radial profile')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    test()
