"""Symbolic upper bounds on a dense chart. One multivariate polynomial, no sampling."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import json,sys
from minors import table,value,orbit,primitive
from flint import fmpz_mpoly_ctx,fmpz_mat
def load(w,n):
    return json.load(open(f'm{w}_{n}_0.json'))
def kernel(d,typ):
    D=d['D']
    matrix=fmpz_mat(d[typ]['rows'] or [[0]*D])
    k,r=matrix.nullspace()
    return [primitive([int(k[i,j]) for i in range(D)]) for j in range(r)]
def check(w,n,cs,typ):
    d=load(w,n)
    O=[orbit(g,n,0) for g in d['graphs']]
    Z=kernel(d,typ)
    print(w,n,typ,'kernel candidates',Z)
    assert len(Z)=={(16,7):1,(14,5):1,(14,6):2}[w,n]
    for c in cs:
        m=n-2-c
        names=['K']+['t%d'%i for i in range(c)]+[f'{s}{i}' for i in range(m) for s in 'xuv']
        ctx=fmpz_mpoly_ctx.get(tuple(names))
        K,*v=ctx.gens()
        soft=[((0,1),(t,0)) for t in v[:c]]
        soft.extend(((x,1),(y,z)) for x,y,z in zip(v[c::3],v[c+1::3],v[c+2::3]))
        A=table(soft,n,0,[1]*n,K)
        polys=[value(o,A)+0*K for o in O]
        print('c',c,'m',m,'full degrees',[int(p.degrees()[0]) if p else '-' for p in polys])
        for z in Z:
            y=sum(p*t for p,t in zip(polys,z))
            bound=m+1 if typ=='growth' else 4
            print('  z',z,'degree',int(y.degrees()[0]) if y else 'zero','terms',len(y),'bound',bound)
            assert all(e[0]<=bound for e in y.monoms())
        if (w,n,c)==(16,7,3):assert any(p and p.degrees()[0]>=4 for p in polys)
check(16,7,range(2,6),'growth')
check(14,5,[1],'legacy')
check(14,6,[1],'legacy')
print('ALL IDENTITIES VERIFIED')
