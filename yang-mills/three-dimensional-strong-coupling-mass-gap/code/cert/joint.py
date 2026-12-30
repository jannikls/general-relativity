from packets import *
from math import factorial
@lru_cache(None)
def around(v):
    return [(b if v==c else c,d) for _,b,c,d in links(*v)]
@lru_cache(None)
def alternatives(d):
    return [(b,c) for _,b,c,_ in links(*d)]
@lru_cache(None)
def distances(v,L):
    dist={v:0}
    for l in range(L):
        for a in list(dist):
            if dist[a]==l:
                for w in nb(a):dist.setdefault(w,l+1)
    return dist
def loops(v,L,first=None):
    dist=distances(v,L//2)
    def step(p,d):
        a=p[-1];n=len(d)
        if n>1 and a==v and p[1]!=p[-2]:
            yield tuple(p[:-1]),tuple(d)
        if n<L:
            for w,x in around(a):
                if (not n and first!=None and w!=first) or (n and w==p[-2]):continue
                if dist.get(w,L+1)<=L-n-1:
                    yield from step(p+[w],d+[x])
    yield from step([v],[])
def parity_set(D):
    return frozenset(d for d,k in Counter(D).items() if k%2)
# Each visit has exactly two incident steps per occurrence.
def moment(P):
    value=Q(1)
    for k in Counter(P).values():
        if k>1:value*=Q(109,100)**(k-1)*Q(2**k,factorial(k+1))
    return value
@lru_cache(None)
def repairs(d):
    # one oriented root per occurrence, with true multiplicities below
    V=Counter()
    for b,c in alternatives(d):
        for p,q in loops(b,8,c):
            s=parity_set(q)
            if d in s:V[s,p]+=Q(1,q.count(d))
    res={}
    for (s,p),w in V.items():res.setdefault(s,[]).append((p,w))
    return res
def build(a):
    z,h=a
    v=next(x for x in reps if arc(x,nb(x)[h])==a)
    N=Counter();L=Counter();J=Counter();S=Counter()
    for p,q in loops(v,12,nb(v)[h]):
        n=len(p);s=parity_set(q)
        L[n]+=1
        if not s:
            N[n]+=moment(p)
            continue
        S[n]+=moment(p)
        d=min(s)
        assert len(alternatives(d))==4
        for r,w in repairs(d).get(s,[]):
            assert not parity_set(q+tuple(next(d for y,d in around(a) if y==b) for a,b in zip(r,r[1:]+r[:1])))
            J[n+len(r)]+=4*w*moment(p+r)
    return N,L,J,S
@lru_cache(None)
def joints():
    profiles=inputs()[0]
    return {a:build(a) for a in sum(profiles,[])}
@lru_cache(None)
def squares(d):
    return {s for s,l in repairs(d).items() if any(len(p)==4 for p,w in l)}
@lru_cache(None)
def endings(d):
    S=repairs(d)
    R=set().union(*(squares(e) for e in set.union(*(set(s) for s in S))))
    hist=Counter()
    for s,l in S.items():
        for u in R:
            if d not in u:
                for p,w in l:hist[s^u,len(p)]+=w*moment(p)
    return hist
def load(t):
    prof,W,T,w=inputs()
    w=w[:]
    f=3*t
    b,c,A=memory()
    y=f*c
    assert 0<y<1
    tail=min(A*y**2/(1-y**2),sum(b[i]*f**i for i in range(2,51,2))/(1-b[50]*f**50) if b[50]*f**50<1 else 10**9)
    def R(m):return 3**m+sum((m-i)*3**(m-i-1)*8*w[i] for i in range(2,m))
    def rest(start,stop):return sum(R(i)*t**(2*i) for i in range(start,stop))+R(stop)*t**(2*stop)*(1+tail)
    for i in range(14,32):w.append(R(i))
    tail0=min(rest(14,j) for j in range(14,32))
    def small(start):return 4*max(sum(n*t**(2*i) for i,n in enumerate(sig) if i>=start and n) for row in short() for sig in set(row))
    M1=16*(sum(R(i)*t**(2*i) for i in range(9,14))+tail0)
    M=small(2)+M1;Mr=small(5)+M1
    @lru_cache(None)
    def terms(a):
        N,L,J,S=joints()[a]
        def evalp(X):return sum(v*t**k for k,v in X.items())
        assert all(N[i]<=W[*a,i]<=L[i] for i in range(4,13,2))
        long=sum(T[*a,n][0]*f**n for n in range(14,81,2))+T[*a,80][1]*f**80*tail
        neutral=evalp(N)+sum(W[*a,n]*t**n for n in range(14,27,2))+tail0
        non=evalp(S)+long
        pairs=evalp(J)+evalp(S)*Mr+long*M
        return neutral,non,pairs
    T0=max(4*sum(terms(a)[1] for a in row) for row in prof[12:])
    assert T0<1
    # last two: short + square, short + nonsquare, long + any
    M6=small(3)+M1
    def last(d,row):
        r=repairs(d)
        g={s:4*sum(w*moment(p)*t**len(p) for p,w in l) for s,l in r.items()}
        Z=Counter()
        for (u,n),v in endings(d).items():Z[u]+=4*v*t**n
        best=max(max(Z.values()),max(g.values()))
        upper=4*sum(terms(a)[1] for a in row)
        assert upper>=sum(g.values())
        return best*4*t**4+sum(g.values())*M6+(upper-sum(g.values()))*M
    T2=max(last(d,row) for d,row in zip(labels,prof[12:]))
    assert T2<T0*M and M6<Q('0.014184') and max(M,Mr)<Q('0.061048')
    def bound(row):
        return 2*sum(v+j+s*T2/(1-T0) for v,s,j in map(terms,row))
    def repeated(a):
        # A square used twice, either in one neutral word or in an identical pair.
        # Marking an outgoing arc gives 1 + 4 per orientation in these units.
        N,L,J,S=joints()[a]
        x=Q(218,300)**4*L[4]
        assert N[8]>=x and J[8]>=4*x
        return 2*5*x*t**8
    # In a surviving group this packet needs another packet at its first label.
    # This applies to the tree root only.
    h=Q(33,1000)
    def restricted(row):return bound(row)-(1-h)*sum(repeated(a) for a in row)
    p=max(restricted(row) for row in prof)
    # Two allowed edges suffice for both orientations. A marked visit
    # must enter and leave along these two edges.
    partial=max(restricted(pair) for row in prof[:12] for pair in combinations(row,2))
    # Forbidden hexagons on two allowed edges. Charge actual shared endpoints when attaching a child.
    partial-=4*t**6
    factor=Q(218,400)**2
    save=Q(218,300)**2
    def child(row):
        load=[bound([a]) for a in row]
        return sum(load)-min((1-factor)*min(load),(1-save)*sum(sorted(load)[:2]))
    ch=max(child(row) for row in prof[12:])
    assert max(bound(row) for row in prof)<Q('0.037663')
    # Check the sharper constants used by the Lean packetBudget lemma.
    assert T0<Q(418217,10**6) and T2<Q(17614,10**6)
    for row in prof:
        B=2*sum(terms(a)[1] for a in row)
        J=restricted(row)-B*T2/(1-T0)
        assert 581783*J+17614*B<=581783*Q(3619,100000)
    print('stages'   ,*[round(float(x),8) for x in [t,T0,T2,M,Mr,tail0,p,partial,ch,(p+ch)/2+partial/3]],flush=True)
    return p,partial,T0,M,Mr,tail0,ch,T2
