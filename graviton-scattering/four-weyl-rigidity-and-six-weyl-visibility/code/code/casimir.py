"""Tensor identity on generators, tested at exact conserved points using mixed differentials."""
from ranks import *
from flint import fmpz_mpoly_ctx
x,y=fmpz_mpoly_ctx.get(('x','y')).gens()
def shift(L,i,j,t):
    v=L.copy()
    v[j]=(tuple(a+t*b for a,b in zip(L[j][0],L[i][0])),L[j][1])
    v[i]=(L[i][0],tuple(a-t*b for a,b in zip(L[i][1],L[j][1])))
    return v
for w,n,b in blocks():
    if b: continue
    rec=json.load(open(f'evidence/block_{w}_{n}_0.json'))
    B=[orbit(n,b,g) for g in rec['graphs']]
    rng=random.Random(301*w+n)
    for _ in range(100):
        L=close([(spin(rng),spin(rng)) for i in range(n-2)],3)
        if all(evaluate(B,L)): break
    v=evaluate(B,L); r=(w-2*n)//2
    total=[0]*len(B)
    for i,j in permutations(range(n),2):
        u=evaluate(B,shift(shift(L,i,j,x),j,i,y))
        total=[a+int((p+0*x)[(1,1)]) for a,p in zip(total,u)]
    expected=12*n*(n-2)+(12*n-8)*r+4*r*r
    assert total==[expected*a for a in v] and all(v)
    print(w,n,'tested columns',len(v),'offdiag',expected,'bound',6*n*(n-1))
