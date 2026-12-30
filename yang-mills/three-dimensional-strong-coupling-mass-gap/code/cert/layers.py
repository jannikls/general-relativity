from finite import *
from geometry import nb,reps
from itertools import combinations
@lru_cache(None)
def geom():
    classes=set()
    for v in reps:
        L=nb(v)
        cl=tuple((i,j) for i in range(4) for j in range(i) if set(nb(L[i]))&set(nb(L[j]))-{v})
        assert cl in [((1,0),),((1,0),(3,2))]
        classes.add(len(cl))
        for i,j in combinations(range(4),2):
            u,w=L[i],L[j]
            agg=Counter(len(set(nb(x))&set(nb(y))-{v,u,w}) for x,y in product(set(nb(u))-{v},set(nb(w))-{v}) if x!=y)
            assert max(agg)<=1 and agg[1]<=int(i//2!=j//2)
    return sorted(classes)

class Wave:
 def __init__(self,O,F):
    self.O=O;self.w=O.w;self.F=F;self.q=O.q
 @lru_cache(None)
 def merge(self,a,t,u,v):
    return max(up(self.F(key(0,0,a+u+v-z,t+l,u+v-z+3*l))*self.q**z,1000**z) for z in range(v+1) for l in range(u+v-z+1))
 @lru_cache(None)
 def single(self,e):
    return tuple(((a,h,0,0),sum(self.w[i,j,l][e]*comb(3,a)*comb(a,i)*comb(a-i,h) for i,j,l in configs(a) if l==h)) for a in range(1,4) for h in range(a+1))
 @lru_cache(None)
 def layer(self,G):
    if not G:return {(0,0,0,0):U}
    D=Counter()
    for (a,t,u,v),x in self.layer(G[:-1]).items():
        e,g=G[-1]
        for (i,j,l,m),y in (self.O.pair(e,g,1) if g else self.single(e)):
            D[a+i,t+j,u+l,v+m]+=x*y
    return {k:up(v,U) for k,v in D.items() if v}
 @lru_cache(None)
 def values(self,G):
    V=0;sq=0
    for (a,t,u,v),x in self.layer(G).items():
        if a==u==0 and v==1:sq+=x
        else:V+=x*self.merge(a,t,u,v)
    return V,sq
 @lru_cache(None)
 def cost(self,G,h):
    V,sq=self.values(G)
    return up(V+sq*h,U)
 @lru_cache(None)
 def new(self,a,t,pairs):
    # At most one overlapping pair, of arbitrary classes
    def cases():
        for i in range(pairs+1):
            for d in range(2*i+1):
                n=a-t-2*i+d; m=t-d
                if min(n,m)<0:continue
                for c in range(m+1):
                    R=((1,0),)*n+((3,0),)*c+((4,0),)*(m-c)
                    if i:
                        for e in ([1] if d<2 else [3,4,5]):
                            for g in ([1,2] if d==0 else [3,4,5]):yield ((e,g),)+R
                    else:yield R
    return min(self.F(key(a,t,0,0)),max(self.cost(G,self.q*U//1000) for G in cases()))
def show(W):
    return [round(x/U**2,7) for x in [sum(W),4*max(sum(v for i,v in enumerate(W) if i>>j&1) for j in range(4)),max(W[1<<i|1<<j] for i in range(4) for j in range(i))]]
