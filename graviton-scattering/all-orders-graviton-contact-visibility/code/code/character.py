"""Exact weight counts in the Koszul quotient. Python standard library only."""

def require(ok, detail="certificate check failed"):
    if not ok:
        raise ValueError(detail)

from collections import defaultdict
from itertools import combinations, product
from functools import lru_cache

@lru_cache(None)
def tables(M,D):
    # Number of multisets of one-particle weight states.
    a=[[defaultdict(int) for _ in range(D+1)] for _ in range(M+1)]
    a[0][0][0,0]=1
    for d in range(D+1):
        for x,y in product(range(-4-d,5+d,2),range(-d,d+1,2)):
            for i in range(1,M+1):
                for k in range(d,D+1):
                    out=a[i][k]
                    for (u,v),c in a[i-1][k-d].items():
                        out[u+x,v+y]+=c
    return a

def dim(m,h,d):
    a=tables(8,8)
    def weight(j,x,y):
        ans=0
        for k in range(d-j+1):
            t=a[m-h][d-j-k]
            ans+=sum(c*t.get((y-v,x-u),0) for (u,v),c in a[h][k].items())
        return ans
    total=0
    for j in range(5):
        for sel in combinations(product((-1,1),repeat=2),j):
            u=sum(z[0] for z in sel)
            v=sum(z[1] for z in sel)
            for x,y in product((0,2),repeat=2):
                total+=(-1)**(j+(x+y)//2)*weight(j,x-u,y-v)
    require(total>=0)
    return total

if __name__=="__main__":
    for m in range(4,9):
        for d in range(0,{4:8,5:6,6:4,7:6,8:4}[m]+1,2):
            for h in range((m+1)//2,m+1):
                print(m,h,d,dim(m,h,d),flush=True)
