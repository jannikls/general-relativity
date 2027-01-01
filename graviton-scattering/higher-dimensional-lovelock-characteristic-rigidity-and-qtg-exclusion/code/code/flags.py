"""D=6 m=4,5. Classify symmetric contractions on flags using exact tangents."""
from exact import *
import random
rng=random.Random(3471)
def vec(): return [rng.randrange(-5,6) for _ in range(4)]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def mix(a,u,b,v): return [a*x+b*y for x,y in zip(u,v)]
def flag():
    a,u,v=vec(),vec(),vec()
    return a,mix(dot(a,v),u,-dot(a,u),v)
def common(a,b):
    # A covector killing two lines, via the 3x3 minors.
    c=vec()
    return [(-1)**i*det([x[:i]+x[i+1:] for x in (a,b,c)]) for i in range(4)]
def basis(m):
    # Split the edges of a 2-regular bipartite graph into two matchings.
    per=list(permutations(range(m)))
    der=[p for p in per if all(i!=j for i,j in enumerate(p))]
    def relabel(g,p): return tuple(sorted((p[i],p[j]) for i,j in g))
    seen=set()
    out=[]
    for a,b in combinations_with_replacement(der,2):
        g=tuple(sorted(list(enumerate(a))+list(enumerate(b))))
        if g in seen:continue
        orbit={relabel(g,p) for p in per}
        seen|=orbit
        out.append(sorted(orbit))
    if m==5:
        # det(x) times the sum over either class of derangements vanishes.
        rel=[]
        for has_pair in [True,False]:
            terms=defaultdict(int)
            for a,b in product(der,repeat=2):
                if any(b[b[i]]==i for i in range(m))!=has_pair:continue
                g=tuple(sorted(list(enumerate(a))+list(enumerate(b))))
                terms[g]+=(-1)**sum(i>j for i,j in combinations(a,2))
            assert all(len({terms[t] for t in o})==1 for o in out)
            rel.append([terms[o[0]] for o in out])
        assert rank(rel)==2
        print('two independent determinant relations',rel)
    return out
def test(m):
    B=basis(m)
    A=[]; G=[]; F=[]
    for _ in range(25):
        a,b=map(list,zip(*(flag() for _ in range(m))))
        def ev():
            x=[[dot(u,v) for v in a] for u in b]
            return [sum(prod(x[i][j] for i,j in g) for g in o) for o in B]
        F.append(ev())
        b[0]=common(a[0],a[1]); b[1]=common(a[0],a[1])
        assert all(dot(x,y)==0 for x,y in zip(a,b))
        assert dot(b[1],a[0])==dot(b[0],a[1])==0
        A.append(ev())
        # Vary flag 0 by the rank-one nilpotent transformation made from a spectator.
        # It preserves incidence in this flag for every t, since b[s](a[s])=0.
        for s in (2,3):
            u,v=a[0],b[0]
            vals=[]
            for t in (-2,-1,1,2):
                a[0]=mix(1,u,-t*dot(b[s],u),a[s])
                b[0]=mix(1,v,t*dot(v,a[s]),b[s])
                assert dot(b[0],a[0])==0
                vals.append(ev())
            a[0],b[0]=u,v
            # 12 times derivative of a polynomial of degree at most four.
            G.append([x-8*y+8*z-w for x,y,z,w in zip(*vals)])
    print('m',m,'orbits',len(B),'rank free / A / A+B',rank(F),rank(A),rank(A+G))
    assert (len(B),rank(F),rank(A),rank(A+G))=={4:(6,6,4,6),5:(15,13,12,13)}[m]
for m in (4,5): test(m)
print("PASS conditional gradient tests")
