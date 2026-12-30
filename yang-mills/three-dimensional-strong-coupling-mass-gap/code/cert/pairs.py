from layers import *
from itertools import permutations
@lru_cache(None)
def profiles():
    possible=[set() for _ in range(3)]
    def code(u,v,A,B):
        out=set()
        L=sorted(set(A)&set(B));d=len(L)
        for X,Y in product(permutations(set(A)-set(B)),permutations(set(B)-set(A))):
            S=tuple(L)+X+Y
            E=tuple((1<<i|1<<j) for i in range(len(S)) for j in range(i)
                for _ in set(nb(S[i]))&set(nb(S[j]))-{u,v})
            out.add(E)
        possible[d].add(max(out))
    for u in reps:
        Z={u}
        for i in range(4):Z.update(y for x in list(Z) for y in nb(x))
        for v in Z:
            if u==v:continue
            from geometry import color
            if color(*u)!=color(*v):continue
            for A,B in product(combinations(nb(u),3),combinations(nb(v),3)):
                code(u,v,A,B)
    # Far pairs have only the within-sibling edges.
    for i,j in product(range(2),repeat=2):
        possible[0].add((3,)*i+(24,)*j)
    return tuple(tuple(sorted(S)) for S in possible)

def row(O,e,g,d):
    res=Counter()
    for r in product(range(4),repeat=3):
        a=O.w[r.count(1),r.count(2),r.count(3)][e]
        if not a:continue
        for s in product(range(4),repeat=3):
            b=O.w[s.count(1),s.count(2),s.count(3)][g]
            if not b:continue
            single=high=hit=must=0
            for i,(l,m) in enumerate(zip(r+(0,)*(3-d),s[:d]+(0,)*(3-d)+s[d:])):
                if l*m:
                    hit+=1
                    if l+m!=3 and l+m!=6:must+=1
                elif l+m:
                    single+=1<<i;high+=int(l+m==3)
            res[single,high,hit,must]+=a*b
    return tuple((k,up(v,U)) for k,v in res.items())
def calc(L):
    O=L.O
    # Admissible sectors all kept, including old tails.
    keys=list(product(range(3),range(3)))
    def build(t,d,pattern):
        data=[]
        for (s,h,r,m),w in pattern:
            n=s.bit_count()
            data.append((s,n,h,r,m,w))
        return data
    @lru_cache(None)
    def mix(n,h,r,m):
        return L.merge(n,h,m,r-m)
    results={}
    for d,t in keys:
        best=[]
        for e,g in product(([1] if t<2 else [3,4,5,6,7,8]),([1,2] if t==0 else [3,4,5,6,7,8])):
            data=build(t,d,row(O,e,g,d))
            for edges in profiles()[d]:
                v=0;z=Counter()
                for s,n,h,r,m,w in data:
                    u=mix(n,h,r,m)
                    if not r:
                        i=sum(1 for a in edges if a&s==a)
                        if n==2:
                            z[2 if s&((1<<d)-1) else min(i,2),h]+=w
                            continue
                        if i<=1 and n<=5:u=min(u,L.new(n,h,i))
                    v+=u*w
                best.append((v,z))
        results[d,t]=best
    X={(d,t):L.F(key(2,t,0,0)) for d,t in keys}
    for l in range(24):
        X={k:min(X[k],max(up(v+sum(X[i]*w for i,w in z.items()),U) for v,z in results[k])) for k in keys}
        X={(d,t):max(X[j,t] for j in range(d+1)) for d,t in keys}
    return X
