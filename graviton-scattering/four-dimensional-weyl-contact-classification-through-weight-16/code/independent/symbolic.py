if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
"""Universal seven-leg test by exterior coordinates on the soft dotted spinors.
Do not specialize the aligned undotted slope or the free soft directions."""
from exact import *
import flint,json
from pathlib import Path
flint.ctx.threads=1
def images(graphs,c):
    ctx=flint.fmpz_mpoly_ctx.get(tuple(['K','t']+['x'+str(i) for i in range(5-c)]))
    K,t,*free=ctx.gens()
    X=[t]*c+free
    # Soft L=(x,1). Dotted hard vectors in the basis of soft T slots are
    # -(x_i+K) and -1. Only one dotted edge occurs, so project to each pair.
    L=[(1,0),(-K,1)]+[(s,1) for s in X]
    T=[[-s-K for s in X],[-1]*5]+[[int(i==j) for j in range(5)] for i in range(5)]
    angles=[[wedge(i,j) for j in L] for i in L]
    keys=[(i,j) for i,j in it.combinations(range(5),2) if j>=c]
    for g,h in graphs:
        assert len(g)==15 and len(h)==1
        # First sum angle tensors classified by image of the dotted edge.
        sums=Counter()
        for perm in it.permutations(range(7)):
            if any(not angles[perm[i]][perm[j]] for i,j in g): continue
            term=math.prod(angles[perm[i]][perm[j]] for i,j in g)
            i,j=[perm[k] for k in h[0]]
            sums[i,j]+=term
        out=[]
        for a,b in keys:
            out.append(sum((v*(T[i][a]*T[j][b]-T[i][b]*T[j][a]) for (i,j),v in sums.items()),0*K))
        yield out
def support(cols):
    return max([p.degrees()[0] for p in cols if p]+[-1]),sum(map(len,cols))
reps=json.loads(Path('screens/data/screens.json').read_text())
cases={}
for host in ('seed37','seed73'):
    z=json.loads(Path('planes/evidence',host,'m16_7_0.json').read_text())
    cases[host]=(z['graphs'],z['null'][0])
z=next(z for z in reps if (z['w'],z['m'],z['b'])==(16,7,0))
cases['screens']=(z['graphs'],[-5,3])
for c in [2,3]:
    ref=None
    for name,(G,(x,y)) in cases.items():
        p,q=images(G,c)
        v=[x*i+y*j for i,j in zip(p,q)]
        deg,terms=support(v)
        assert deg==(4 if c==2 else -1)
        if c==3: assert max(support(p)[0],support(q)[0])==4
        if c==2:
            if ref is None: ref=v
            u0=next(i for i,w in enumerate(ref) if w)
            mon=next(iter(ref[u0].to_dict()))
            a,b=v[u0].to_dict()[mon],ref[u0].to_dict()[mon]
            assert a*b and all(i*b==j*a for i,j in zip(v,ref))
            print(name,'identity to first null vector on c=2, scale',a//math.gcd(a,b), '/',b//math.gcd(a,b))
        print(name,'c',c,'soft wedges',len(v),'column (degrees,terms)',support(p),support(q),'kernel',(x,y),'degree',deg,'terms',terms)
print('For c>=4 at least 16 aligned angle endpoints in 15 edges. For c<=1 cutoff exceeds degree 5.')
print('PASS')
