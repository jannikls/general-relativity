"""Independent cycle-index recurrence with exterior powers decomposed into irreps."""

def require(ok, detail="certificate check failed"):
    if not ok:
        raise ValueError(detail)

from functools import lru_cache
from collections import defaultdict
from itertools import product
@lru_cache(None)
def symmetric(n,d):
    if n==0:return {(0,0):1} if d==0 else {}
    row=defaultdict(int)
    # n h_n = sum_{k=1}^n psi_k(h_1) h_{n-k}, including the derivative grading.
    for k in range(1,n+1):
        for j in range(d//k+1):
            smaller=symmetric(n-k,d-k*j)
            for x,y in product(range(-4-j,5+j,2),range(-j,j+1,2)):
                for (u,v),z in smaller.items():
                    row[u+k*x,v+k*y]+=z
    require(all(v%n==0 for v in row.values()))
    return {p:w//n for p,w in row.items()}
@lru_cache(None)
def irreps(n,d):
    w=symmetric(n,d)
    out={}
    for (x,y),z in w.items():
        if min(x,y)<0:continue
        v=z-w.get((x+2,y),0)-w.get((x,y+2),0)+w.get((x+2,y+2),0)
        require(v>=0)
        if v:out[x,y]=v
    return out
def cg(a,b,c):return abs(a-b)<=c<=a+b and (a+b+c)%2==0
def count(m,h,d):
    ext=[[(0,0)],[(1,1)],[(2,0),(0,2)],[(1,1)],[(0,0)]]
    terms=[]
    for j,w in enumerate(ext):
        total=0
        for k in range(d-j+1):
            for (a,b),c in irreps(h,k).items():
                for (y,x),t in irreps(m-h,d-j-k).items():
                    total+=c*t*sum(cg(a,x,u) and cg(b,y,v) for u,v in w)
        terms.append((-1)**j*total)
    return terms
seen=set()
for line in open('dimensions.txt'):
    m,h,d,n=map(int,line.split())
    require((m,h,d) not in seen)
    seen.add((m,h,d))
    parts=count(m,h,d)
    require(sum(parts)==n)
    print(m,h,d,*parts,'=',sum(parts))
require(seen)
print('All cycle-index dimensions agree')

