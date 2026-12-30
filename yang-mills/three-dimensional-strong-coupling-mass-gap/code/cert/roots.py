from pairs import *
@lru_cache(None)
def counts(v,I):
    # Disjoint arrivals only. Count all subsets with a given size at each neighbour.
    P=[nb(v)[i] for i in I]
    sets=[tuple(set(nb(x))-{v}) for x in P]
    out=Counter()
    for R in product(*[[s for k in (1,2,3) for s in combinations(A,k)] for A in sets]):
        T=sum(R,())
        if len(set(T))<len(T) or len(T)>5:continue
        c=sum(len(set(nb(x))&set(nb(y))-set(P)) for x,y in combinations(T,2))
        if c<=1:out[tuple(map(len,R)),c]+=1
    return tuple(sorted(out.items()))
@lru_cache(None)
def types():
    d={}
    for v in reps:
        L=nb(v)
        k=sum(bool(set(nb(u))&set(nb(t))-{v}) for u,t in combinations(L,2))
        T=tuple(counts(v,I) for a in range(2,5) for I in combinations(range(4),a))
        if k in d:assert d[k][0]==T
        d[k]=T,v
    return sorted((k,v) for k,(T,v) in d.items())
def root(L,X):
    geom()
    @lru_cache(None)
    def cost(E,n):
        if not n:return [1]
        a=n[-1]
        c=[sum(comb(a-l,i)*L.w[i,j,l][E[-1]] for i,j,z in configs(a) if z==l)*comb(a,l) for l in range(a+1)]
        out=[0]*(sum(n)+1)
        for i,x in enumerate(cost(E[:-1],n[:-1])):
            for j,y in enumerate(c):out[i+j]+=x*y
        return out
    @lru_cache(None)
    def improve(a,h,c):
        f=L.F(key(a,h,0,0))
        v=L.new(a,h,c)
        if a==2:v=min(v,X[c,h])
        return f-v
    @lru_cache(None)
    def benefit(E,n,c):
        return sum(x*improve(sum(n),j,c) for j,x in enumerate(cost(E,n)))
    @lru_cache(None)
    def independent(E,D):
        return sum(cnt*benefit(E,n,c) for (n,c),cnt in D)//U**(len(E)-1)
    def calc(k,v,r):
        I=tuple(i for i,e in enumerate(r) if e)
        D=counts(v,I)
        for E in product(*[([3,4,5] if e==3 else [e]) for e in r]):
            G=[]
            for i in [0,2]:
                e,g=E[i:i+2]
                if i//2<k and e*g:G.append((e,g))
                else:
                    for y in [e,g]:
                        if y:G.append((1 if y<=2 else min(4,y),0))
            V,sq=L.values(tuple(sorted(G)))
            sav=independent(tuple(1 if E[i]<3 else min(E[i],4) for i in I),D)
            assert V>=sav
            yield V-sav,sq
    def compute(h,which=0):
        W=[0]*16
        for k,v in types():
            if which and k!=which:continue
            R=[0]*16
            for r in product(range(4),repeat=4):
                a=4-r.count(0);t=r.count(3);x=L.w[r.count(1),r.count(2),t][0]
                if a<2 or not x:continue
                I=sum(1<<j for j,z in enumerate(r) if z)
                u=max(up(V+sq*h,U) for V,sq in choices(k,v,r))
                R[I]+=x*min(L.F(key(a,t,0,0)),u)
            W=list(map(max,zip(W,R)))
        return W
    @lru_cache(None)
    def choices(k,v,r):return list(calc(k,v,r))
    return compute
