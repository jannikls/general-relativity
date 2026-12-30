"""Independent positional calculation. Exact integer inequalities after directed Arb endpoints."""
from collections import Counter
from functools import lru_cache
from itertools import product,combinations,permutations,combinations_with_replacement
from fractions import Fraction
from pathlib import Path
import json,re,math
assert __debug__
cache=lru_cache(None)
D=10**14
ceil=lambda x,b:-(-x//b)
P=[0,373,508,727]
H=[0,136,307,595]
Q=1012
saved=json.loads(Path('logs/results.json').read_text())['SU3']
dim=lambda p,q:(p+1)*(q+1)*(p+q+2)//2
# LR with at most three rows by two horizontal strips (Jacobi-Trudi).
@cache
def strips(shape,n):
    a,b,c=shape
    return [(a+n-j-k,b+j,c+k) for j in range(min(n,a-b)+1)
            for k in range(min(n-j,b-c)+1)]
def lr(p,q,r,s):
    z=Counter()
    for sign in [0,1]:
        if s<sign:continue
        for v in strips((p+q,q,0),r+s+sign):
            for a,b,c in strips(v,s-sign):
                z[a-b,b-c]+=1-2*sign
    assert min(z.values())>=0
    return +z
@cache
def weights(p,q):
    # Gelfand-Tsetlin branching to the two diagonal angles.
    return Counter((2*k-i-j,2*i+2*j-k-p-2*q)
        for i in range(q,p+q+1) for j in range(q+1) for k in range(j,i+1))
def alternant(p,q,r,s):
    # Weyl reflection of rho-shifted monomials, in GL3 lift.
    z=Counter()
    for (x,y),c in weights(r,s).items():
        v=[x+y+p+q+2,y+q+1,0]
        if len(set(v))<3:continue
        a,b,d=sorted(v,reverse=True)
        z[a-b-1,b-d-1]+=c*(-1)**sum(v[i]<v[j] for i,j in [(0,1),(0,2),(1,2)])
    assert min(z.values())>=0
    return +z
def reps(n):return [(i,k-i) for k in range(n+1) for i in range(k+1)]
def check_lr():
    num=0
    for p,q in reps(18):
        for r,s in reps(6 if p+q<=6 else 2):
            z=lr(p,q,r,s);num+=1
            assert z==alternant(p,q,r,s)
            assert all((u-v-p+q-r+s)%3==0 for u,v in z)
            assert sum(dim(*k)*v for k,v in z.items())==dim(p,q)*dim(r,s)
            assert z[0,0]==int((p,q)==(s,r))
            if r+s==1:
                a=r-s
                assert z==Counter(k for k in [(p+a,q),(p-a,q+a),(p,q-a)] if min(k)>=0)
    assert num==1756
    print('independent LR, alternant products',num)
def sector(p,q):
    return p+2*q if p+q<2 else (3 if p+q==2 else 6)+(p-q)%3
W={}
def setup():
    for line in Path('logs/bridge256.log').read_text().splitlines():
        if not line.startswith('tensor 2000'):continue
        a,b,c=map(int,line.split()[2:5]);n=a+b+c
        vals=list(map(int,re.findall(r',([0-9]+)\]e-14',line)))
        possible={(0,0)}
        for y in [(1,0)]*a+[(0,1)]*b:
            possible={t for x in possible for t in lr(*x,*y)}
        columns={sector(*x) for x in possible}
        for e,v in enumerate(vals):
            if (not c and e not in columns) or (c==1 and ((n==1 and e<3) or (n==2 and e==0))):vals[e]=0
            else:vals[e]=ceil(v*211**n,200**n)
        if not n:vals[0]=D
        assert len(vals)==9
        if n<=3:
            for i in range(3):assert vals[3]+vals[3+i]>=2*vals[6+i]
        W[a,b,c]=vals
    assert len(W)==35
    for (a,b,c),v in W.items():assert v==[W[b,a,c][j] for j in (0,2,1,3,5,4,6,8,7)]
@cache
def options(e,k):
    res=[]
    for a in product(range(4),repeat=k):
        w=W[a.count(1),a.count(2),a.count(3)][e]
        if w:res.append((a,w))
    return res
def infinite():
    maxima=[]
    for j in [1,2,3]:
        for high in [False,True]:
            choices=[(1000,727,727,595,1000)]
            for i in range(j,4):
                x=P[i-1]
                choices.extend([(x,Q,x,x,P[i]),(x,x,Q,x,P[i])])
                if high or i!=j or j==3:choices.append((H[i-1],x,x,Q,H[i]))
            bound=0
            for profile in product(choices,repeat=j):
                if j==3 and choices[0] not in profile:continue
                for e in (range(3,9) if high else (1,2)):
                    y=sum(w*math.prod(l[c] for l,c in zip(profile,a)) for a,w in options(e,j))
                    bound=max(bound,Fraction(y*1000,D*(H if high else P)[j]*math.prod(l[4] for l in profile)))
            maxima.append(bound)
    assert maxima==list(map(Fraction,saved['tail'])) and max(maxima)<1
    print('six all-size maxima',*[round(float(x),12) for x in maxima])
# Use explicit numbers of light and heavy sites instead of totals.
def state(l,h,r,s,i=0,j=0):
    assert min(l,h,r,s,i,j)>=0 and i<=r and j<=s and i+j<=3
    if not (i+j) and (l+h,h)<(r+s,s):return (r,s,l,h,0,0)
    return (l,h,r,s,i,j)
def cap(l,h,r,s,i,j):
    return ceil(D*727**(l+r-i)*595**(h+s-j)*508**i*307**j,1000**(l+h+r+s))
V={}
def value(l,h,r,s,i=0,j=0):
    k=state(l,h,r,s,i,j)
    if k in V:return V[k]
    k=state(l,h,r,s)
    return V[k] if k in V else cap(*k)
def optional(a,b):return a+b in [3,6]
@cache
def finish(l,h,r,s,i,j,u,v):
    # All optional versus forced collisions, all high/low assignments.
    return max(value(l,h,r+n-g,s+g,i+n-g,j+g)*Q**z*1000**(3-z)
               for z in range(v+1) for n in [u+v-z] for g in range(n+1))
@cache
def transition(e,sites):
    res=Counter()
    for letters,w in options(e,len(sites)):
        r=s=i=j=u=v=0
        for a,b in zip(sites,letters):
            if a==0:
                r+=b in (1,2);s+=b==3
            elif not b:
                i+=a<3;j+=a==3
            else:
                r-=a<3;s-=a==3
                if optional(a,b):v+=1
                else:u+=1
        res[r,s,i,j,u,v]+=w
    return res
@cache
def pair(e,g,d):
    res=Counter()
    for a,w in options(e,3):
        for b,y in options(g,3):
            mask=h=u=v=0
            for t,(x,z) in enumerate(zip(a+(0,)*(3-d),b[:d]+(0,)*(3-d)+b[d:])):
                if x*z:
                    v+=optional(x,z);u+=not optional(x,z)
                elif x+z:
                    h+=x+z==3;mask|=1<<t
            res[mask,h,u,v]+=w*y
    return res
@cache
def grouped(e,g,d):
    out=Counter()
    for (mask,h,u,v),w in pair(e,g,d).items():out[mask.bit_count()-h,h,u,v]+=w
    return {k:ceil(v,D) for k,v in out.items()}
def legal(n,b,d):
    if b<d or not b:return d==0
    M=lambda a:min(a*(a-1),a*(a+1)//2)
    a,r=divmod(n*d,b)
    return b*a*(a-1)//2+a*r<=M(n) and n*d*(d-1)//2<=M(b)
# contacts of opposite classes
def patterns(n,b,s,z,heavy):
    for d in range(z+1):
        if not legal(n,b+s,d):continue
        for contacts in combinations_with_replacement([1,2,3],d):
            if contacts.count(3)>s or d-contacts.count(3)>b:continue
            for e in ([3,4,5] if heavy else [1]):
                yield transition(e,contacts+(0,)*(z-d))
@cache
def rows(*a):return tuple(patterns(*a))
def viable(k,bound):
    l,h,r,s,i,j=k
    for a,b,c,d,marks in [(l,h,r,s,None),(r,s,l,h,(i,j))]:
        for heavy in [False,True]:
            num=(a,b)[heavy]
            if i+j:num=marks[heavy] if marks else 0
            if not num:continue
            A,B=a-int(not heavy),b-int(heavy)
            for row in rows(num,c,d,2 if i+j else 3,heavy):
                lhs=sum(w*finish(A,B,c+x,d+y,*z) for (x,y,*z),w in row.items())
                if lhs>bound*D*10**9:break
            else:return 'single'
    if r+s==0 and l>=2:
        for d,e in product(range(2 if l>=4 else 3),(1,2)):
            row=grouped(1,e,d)
            lhs=sum(w*finish(l-2,h,x,y,0,0,u,v) for (x,y,u,v),w in row.items())
            if lhs>bound*D*10**9:break
        else:return 'pair'
def witness():
    keys=sorted((l,h,r,s,i,j) for n in range(19) for l in range(n+1) for h in range(n-l+1)
             for r in range(n-l-h+1) for s in [n-l-h-r]
             for i in range(min(3,r)+1) for j in range(min(3-i,s)+1)
             if (i+j and n<=9) or (not i+j and (l+h,h)>=(r+s,s)))
    keys.sort(key=lambda t:(t[0]+t[1],t[1],t[2]+t[3],t[3],t[4],t[5]))
    ys=json.loads(Path('logs/witness.json').read_text())
    assert len(keys)==len(ys)==6505 and ys[0]==D
    V.update(zip(keys,ys))
    stats=Counter()
    for k,y in V.items():
        assert type(y)==int and 0<=y<=cap(*k)
        if y==cap(*k):stats['cap']+=1;continue
        a=viable(k,y)
        assert a,(k,y)
        stats[a]+=1
    assert stats=={'cap':16,'single':6485,'pair':4}
    assert not viable(state(2,0,0,0),0)
    assert max(value(0,0,1,0,1,0),value(0,0,0,1,0,1))<17*D//1000
    print('Bellman',dict(stats),'zero mutation rejected',flush=True)
# Geometry in doubled midpoint coordinates. A link has a unique odd component.
def shift(x,i,n):return tuple(q+(a==i)*n for a,q in enumerate(x))
def axis(x):return next(i for i,t in enumerate(x) if t%2)
def typ(x):return sum(((c//2)%2)<<i for i,c in enumerate(x)),axis(x)
def color(x):
    p,i=typ(x)
    return next(j for j,k in enumerate([0,3,5,6]) if [0,0,2,3,3,1,2,1][p^k]==i)
@cache
def adj(x):
    i=axis(x)
    edges={}
    for j in range(3):
        if j==i:continue
        for sign in [1,-1]:
            c=shift(x,j,sign)
            L=[shift(c,j,-1),shift(c,i,1),shift(c,j,1),shift(c,i,-1)]
            assert set(map(color,L))=={0,1,2,3}
            y=next(v for v in L if color(v)==3-color(x))
            edges[y]=next(v for v in L if color(v)==3)
    assert len(edges)==4 and len(set(edges.values()))==4
    return edges
@cache
def neighbors(x):return set(adj(x))
centers=[shift(v,i,1) for v in product([0,2],repeat=3) for i in range(3) if color(shift(v,i,1)) in (1,2)]
def check_graph():
    s=dict(zip(sorted(map(typ,centers)),[1 if a=='+' else -1 for a in '++--++++----']))
    for v in product([0,2],repeat=3):
        for i in range(3):assert color(shift(v,i,1))==color(shift(v,i,-1))
        for i,j in combinations(range(3),2):
            c=shift(shift(v,i,1),j,1)
            signs=[a*s[typ(x)] for x,a in [(shift(c,j,-1),1),(shift(c,i,1),1),(shift(c,j,1),-1),(shift(c,i,-1),-1)] if color(x) in (1,2)]
            assert len(signs)==2 and sum(signs)==0
    height=lambda x:sum(a*b for a,b in zip(x,(-6,-5,-5)))
    squares=0
    for v in centers:
        L=tuple(adj(v));edges=[]
        assert sorted((height(w)>height(v))-(height(w)<height(v)) for w in L)==[-1,-1,1,1]
        for i,j in combinations(range(4),2):
            x,y=L[i],L[j]
            common=(neighbors(x)&neighbors(y))-{v}
            assert len(common)<=1
            for z in common:
                squares+=1;edges.append((i,j))
                assert len({adj(v)[x],adj(v)[y],adj(z)[x],adj(z)[y]})==4
        assert edges in [[(0,1)],[(0,1),(2,3)]]
    assert len(centers)==12 and squares==16
    print('12 signed types, distinct D on',squares,'rooted squares')
def geometry():
    types=[set() for _ in range(3)]
    def add(d,slots,parents):
        # Keep coordinate order, including redundant private permutations.
        E=[((1<<i)+(1<<j)) for i,j in combinations(range(len(slots)),2)
            for _ in (neighbors(slots[i])&neighbors(slots[j]))-parents]
        types[d].add(tuple(sorted(E)))
    for a in centers:
        near={a}
        for _ in range(4):near={y for x in near for y in neighbors(x)}
        for b in near-{a}:
            for x,y in product(neighbors(a),neighbors(b)):
                A=neighbors(a)-{x};B=neighbors(b)-{y}
                d=len(A&B);assert d<=2
                slots=sorted(A&B)+sorted(A-B)+sorted(B-A)
                add(d,slots,{a,b})
                # If both hits are private, padding by the full triples
                # omitting each parent must add no further common position.
                for u,v in combinations(slots[d:],2):
                    U=neighbors(u)-({a} if u in A else {b})
                    V0=neighbors(v)-({a} if v in A else {b})
                    assert not (U&V0&{a,b})
    for i,j in product(range(2),repeat=2):types[0].add((3,)*i+(24,)*j)
    return types
@cache
def merge(l,h,u,v):
    return ceil(finish(0,0,l,h,0,0,u,v),10**9)
@cache
def weights_one(e):
    hist=Counter()
    for a,w in options(e,3):hist[a.count(1)+a.count(2),a.count(3),0,0]+=w
    return hist
@cache
def weights_two(e,g):
    hist=Counter()
    for (m,h,u,v),w in pair(e,g,1).items():hist[m.bit_count()-h,h,u,v]+=w
    return hist
@cache
def expand(groups):
    if not groups:return {(0,0,0,0):1}
    e,g=groups[0]
    z=Counter()
    for (l,h,u,v),x in (weights_two(e,g) if g else weights_one(e)).items():
        for (i,j,a,b),y in expand(groups[1:]).items():z[l+i,h+j,u+a,v+b]+=x*y
    return z
@cache
def total(groups,allowance):
    return sum(c*(allowance if k==(0,0,0,1) else merge(*k)) for k,c in expand(groups).items())
@cache
def wave(n,h,d):
    best=0
    for count in range(h+1):
        solo=(1,)*(n-h)+(3,)*count+(4,)*(h-count)
        best=max(best,total(tuple((e,0) for e in solo),Q*D//1000))
        if d:
            for i,j in combinations(range(n),2):
                rest=tuple((e,0) for a,e in enumerate(solo) if a not in (i,j))
                for e,g in product(*[([k,k+1] if k in [1,4] else [3]) for k in (solo[i],solo[j])]):
                    best=max(best,total(((e,g),)+rest,Q*D//1000))
    return min(value(n-h,h,0,0),ceil(best,D**n))
def pair_steps():
    G=geometry()
    assert list(map(len,G))==[344,44,1]
    print('oriented profile counts',list(map(len,G)),flush=True)
    records={}
    for d,h in product(range(3),repeat=2):
        data=set()
        for e,g in product([1] if h<2 else [3,4,5],[1,2] if not h else [3,4,5]):
            for E in G[d]:
                x=0;multipliers=[0]*9
                for (m,j,u,v),w in pair(e,g,d).items():
                    n=m.bit_count()
                    if not u+v:
                        c=sum((m&a)==a for a in E)
                        if n==2:
                            i=2 if m&((1<<d)-1) else c
                            multipliers[3*i+j]+=w
                            continue
                        if c<=1 and n<=5:
                            x+=w*wave(n,j,c);continue
                    x+=w*merge(n-j,j,u,v)
                data.add((x,tuple(multipliers)))
        records[d,h]=data
    sol=[value(2-h,h,0,0) for d,h in records]
    for _ in range(24):
        new=[]
        for (d,h),data in records.items():
            w=max(x+sum(a*b for a,b in zip(t,sol)) for x,t in data)
            new.append(max(new[-3] if d else 0,min(sol[3*d+h],ceil(w,D*D))))
        sol=new
    assert all(x<=y for x,y in zip(sol,saved['pairs']))
    print('24-step pairs',sol,flush=True)
    return sol
@cache
def positional(v,m):
    L=[x for i,x in enumerate(adj(v)) if (m>>i)&1]
    result=Counter()
    sets=[neighbors(x)-{v} for x in L]
    for S in product(*[sum([list(combinations(A,n)) for n in (1,2,3)],[]) for A in sets]):
        T=sum(S,())
        if len(T)>5 or len(set(T))<len(T):continue
        c=sum(len((neighbors(x)&neighbors(y))-set(L)) for x,y in combinations(T,2))
        if c<=1:
            if len(T)==2:
                assert len((neighbors(T[0])-{L[0]})&(neighbors(T[1])-{L[1]}))==c
            result[tuple(map(len,S)),c]+=1
    return tuple(sorted(result.items()))
@cache
def signed(e,n):
    hist=Counter()
    for a,w in options(e,n):
        if 0 not in a:hist[a.count(3)]+=w
    return hist
@cache
def polynomial(E,ns):
    if not E:return {0:1}
    hist=Counter()
    for i,x in signed(E[0],ns[0]).items():
        for j,y in polynomial(E[1:],ns[1:]).items():hist[i+j]+=x*y
    return hist
def roots(sol):
    @cache
    def discounts(E,placements):
        acc=0
        for (ns,c),cnt in placements:
            n=sum(ns)
            for h,y in polynomial(E,ns).items():
                improved=wave(n,h,c)
                if n==2:improved=min(improved,sol[3*c+h])
                acc+=cnt*y*(value(n-h,h,0,0)-improved)
        return acc
    for name,q,limits in [('unrestricted',1012,(470,260,120)),('surviving',95,(360,205,59))]:
        worst=[0]*16
        for v in centers:
            table=[0]*16
            L=tuple(adj(v))
            for a,w in options(0,4):
                n=4-a.count(0);h=a.count(3)
                if n<2:continue
                m=sum(1<<j for j,y in enumerate(a) if y)
                best=0
                for E in product(*[([3,4,5] if e==3 else [e]) for e in a]):
                    groups=[]
                    for i in (0,2):
                        x,y=E[i:i+2]
                        if x*y and (neighbors(L[i])&neighbors(L[i+1]))-{v}:groups.append((x,y))
                        else:groups.extend((j,0) for j in (x,y) if j)
                    raw=total(tuple(sorted(groups)),q*D//1000)
                    cut=discounts(tuple(e for e in E if e),positional(v,m))
                    assert raw>=cut
                    best=max(best,raw-cut)
                table[m]+=w*min(value(n-h,h,0,0),ceil(best,D**n))
            worst=list(map(max,zip(worst,table)))
        assert all(x<=y for x,y in zip(worst,saved[name]))
        sums=[sum(worst),max(sum(worst[i] for i in range(16) if i>>j&1) for j in range(4)),
              max(worst[i] for i in range(16) if i.bit_count()==2)]
        print(name,'raw scale 1e28',worst,'budgets',*[round(x/D**2,12) for x in sums])
        assert all(x*10000<y*D**2 for x,y in zip(sums,limits))
if __name__=='__main__':
    check_lr()
    setup()
    infinite()
    witness()
    check_graph()
    roots(pair_steps())
    print('bellman OK')
