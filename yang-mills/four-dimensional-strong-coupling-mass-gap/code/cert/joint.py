"""SU(2) joint moment / label test and all-length comparison."""
from packets import *
from check import upper_exp
from math import factorial
from controls import powers
import json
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
        if k>1:value*=Q(103,100)**(k-1)*Q(2**k,factorial(k+1))
    return value
@lru_cache(None)
def repairs(d):
    # one oriented root per occurrence, with true multiplicities below
    V=Counter()
    for b,c in alternatives(d):
        for p,q in loops(b,6,c):
            s=parity_set(q)
            if d in s:V[s,p]+=Q(1,q.count(d))
    res={}
    for (s,p),w in V.items():res.setdefault(s,[]).append((p,w))
    return res
def live_labels(p,q,sig):
    # For paths p contains both terminal sites. A loop has no repeated
    # closing vertex. The full visit stack provides the factorial order.
    seen={}
    for i,a in enumerate(p):seen.setdefault(a,[]).append(i)
    active={}
    for d in sig:
        i=q.index(d)
        e={p[i],p[(i+1)%len(p)]}
        A=[(x,y) for x,y in alternatives(d) if {x,y}!=e]
        assert len(A)==5
        active[d]=[(x,y,seen.get(x,[-1])[-1],seen.get(y,[-1])[-1]) for x,y in A]
    return seen,active
def add_visits(seen,r):
    count=Counter();z=Q(1)
    for x in r:
        m=len(seen.get(x,()))+count[x]
        if m:z*=Q(206,100*(m+2))
        count[x]+=1
    return z
@lru_cache(None)
def short_join():
    v=reps[0]; neutral=Counter();ordinary=Counter();joint=Counter()
    aux=Counter()
    for p,q in loops(v,12):
        n=len(p); sig=parity_set(q); ordinary[n]+=2
        if not sig:
            neutral[n]+=2*moment(p)
            continue
        if n>10:continue
        d=min(sig)
        # Exact pending label, both endpoints and their latest visits.
        seen,active=live_labels(p,q,sig)
        aux[n,sum(i>=0 for _,_,x,y in active[d] for i in (x,y))]+=1
        for r,w in repairs(d).get(sig,[]):
            assert not parity_set(q+tuple(next(d for y,d in around(a) if y==b) for a,b in zip(r,r[1:]+r[:1])))
            # Check all shared endpoints against the saved visits, then
            # include the full (untruncated) factorial for the pair.
            for x,y,i,k in active[d]:
                if x in r:assert (i>=0)==(x in p)
                if y in r:assert (k>=0)==(y in p)
            value=moment(p)*add_visits(seen,r)
            assert value==moment(p+r)
            joint[n+len(r)]+=8*w*value
    return ordinary,neutral,joint,aux
def estimate(t,c,C,ww,c2,C2):
    prof,T,w,M=inputs()
    w=w+list(ww)
    f=5*t;y=f*c
    assert y<1 and C>=1
    H=C*y*y/(1-y*y)
    z=f*c2
    assert C2>=C and z<y
    Ht=C2*(sum(z**i for i in range(2,133,2))+z**132*y*y/(1-y*y))
    S=2*sum(sum(T[h,n][0]*f**n for n in range(2,133,2))+T[h,132][1]*f**132*Ht for h in prof)
    def R(m):return 5**m+sum((m-i)*5**(m-i-1)*6*w[i]*4 for i in range(2,m))
    tail0=R(14)*t**28*(1+H)
    ordinary,neutral,joint,_=short_join()
    small=sum(v*t**k for k,v in ordinary.items() if k<=10)
    S0=sum(v*t**k for k,v in neutral.items())+12*(sum(w[i]*t**(2*i) for i in range(7,14))+tail0)
    L=short()
    Mrest=sum(4*L[i]*t**(2*i) for i in (4,5,6))+24*(sum(R(i)*t**(2*i) for i in range(7,14))+tail0)
    M=Mrest+max(4*L[2]*t**4,4*L[3]*t**6)
    assert 2*S<1 and small<=S
    J=sum(v*t**k for k,v in joint.items())
    # All unweighted roots through 10 are explicit in S. Remove neutral ones
    # at these lengths before the first repair and all longer chains.
    certain=sum(v*t**k for k,v in neutral.items() if k<=10)
    P=S0+J+(small-certain)*Mrest+(S-small)*M+(S-certain)*2*S*M/(1-2*S)
    return S,S0,J,small,Mrest,M,P,P+(P-28*t**6)*upper_exp(P)/3
def ordinary_orbits():
    # Keep directions, ignore the D color distinction in unlabelled rows.
    v=((0,0,0,0),dirs[3]);arcs={}
    for p in permutations(range(4)):
        for y in product(range(2),repeat=4):
            def move(v,s):
                x,i=v
                return mov(tuple(y[j]+s[j]*x[p.index(j)] for j in range(4)),p[i],-(s[p[i]]<0)),p[i]
            if any((color(x,i) in (1,2))!=(color(*move((x,i),(1,)*4)) in (1,2))
                   for x in product(range(2),repeat=4) for i in range(4)):continue
            for signs in product([-1,1],repeat=4):
                x,i=move(v,signs)
                for k in (0,2):
                    z,j=move(nb(v)[k],signs)
                    key=parity(x),i,tuple(a-b for a,b in zip(z,x)),j
                    assert arcs.setdefault(key,k)==k
    assert Counter(arcs.values())=={0:64,2:128}
def memory():
    ordinary_orbits()
    from ball import data
    assert Path('cert/ball.inc').read_text()==data()
    lines=Path('logs/memory.log').read_text().splitlines()
    assert lines[0]=='memory 14 states 3100985 starts 2'
    K=[]
    for p in (1,2):
        section=lines[lines.index('power '+str(p))+1:]
        section=section[:next((j for j,r in enumerate(section) if r.startswith("power ")),len(section))]
        steps={int(row[1]): tuple(map(int,row[2:])) for row in map(str.split,section) if row[0]=="step"}
        bases={int(row[1].split("=")[1]):int(row[2].split("=")[1]) for row in map(str.split,section) if row[0]=="loss_base"}
        assert bases=={i:steps[i][1] for i in [35,36]}
        lo,hi,c=steps[36]
        den=bases[35]
        assert 0<lo<=hi<=den
        c=Q(c,10**8)
        m=[tuple(map(int,r.split()[2:])) for r in section if r.startswith("loss 36 ")]
        assert [j for j,_ in m]==list(range(1,14))
        # T^n 1 <= c^n + T^(n-j) T^j(1-v/max v)
        # memory.cpp starts its loss iteration with max(f36)-f36.
        # We use v=f35. Since f36 <= c*v, for every j
        # T^j(den-v) <= T^j(hi-f36)/c + (den-hi/c)*1.
        assert 0<hi==bases[36]<=den*c and 0<c<1
        d=(Q(m[6][1])/c+den-hi/c)/den
        assert 0<=d<c**7
        # Count six transitions from a bare arc. Older history can only
        # reduce the product. Test all six directions at a transitive site.
        def repeats(path):
            if len(path)==8:return int(len(set(path))<8)
            return sum(repeats(path+(w,)) for w in nb(path[-1]) if w!=path[-2])
        start=reps[0]
        hist=sorted(repeats((start,w)) for w in nb(start))
        assert hist==[480]*2+[563]*4
        bad=hist[0]
        assert bad==480
        revisit=Q(2060 if p==1 else 1415,3000)
        base6=1-Q(bad,5**6)*(1-revisit)
        C=max(c**-5,base6/c**6,1/(1-d/c**7))
        K.append((c,C))
    return K
def extended():
    w={}
    for s in Path('logs/extended.log').read_text().splitlines()[:-1]:
        h,n,r=map(int,s.split()[1:]);w[h,n]=r
    assert w[0,22]>=19931040 and w[2,22]>=20901844
    return tuple(max(w[0,n],w[2,n]) for n in (24,26))
def obstruction():
    v=reps[0]; D=distances(v,7);counts={(v,v):1}
    P=Q(0);a=[]
    for i in range(1,15):
        t=Counter()
        for (x,y),z in counts.items():
            for w in nb(y):
                if w!=x and D.get(w,99)<=14-i:t[y,w]+=z
        counts=t
        num=sum(z for (x,y),z in t.items() if y==v)
        a.append(num);P+=Q(num,6*5**(i-1))
    assert P<Q(28,1000)
    # 2/(2+r) >= (2/3)^r, log(3/2)<1/2.
    b=Q(85,100)
    assert 5*b/4*(1+b*b/12)*(1-b*b/8)*(1-P/2)>1
    return a
def open_control():
    v=reps[0];u,d=around(v)[0];H={d};D=distances(u,4)
    cnt=Counter()
    def grow(p,q):
        n=len(q)
        if p[-1]==u:
            sig=parity_set(q)-H
            seen,active=live_labels(p,q,sig)
            cnt[n,0]+=1
            if not active:cnt[n,1]+=1
            else:
                for s,L in repairs(min(active)).items():
                    if s-H!=sig:continue
                    for r,w in L:
                        if u in r or v in r:continue
                        assert not (parity_set(q)^s)-H
                        assert 0<add_visits(seen,r)<=1 and w>0
                        cnt[n,len(r)]+=1
            return
        if n==7:return
        for w,e in around(p[-1]):
            if w==v or (n and w==p[-2]) or (not n and w==u):continue
            if D.get(w,99)<=6-n:grow(p+(w,),q+(e,))
    grow((v,),())
    return sorted((*k,v) for k,v in cnt.items())
def run2():
    ww=extended()
    (c,C),(d,D)=memory()
    print('memory constants',*[float(v) for v in [c,C,d,D]],ww,flush=True)
    t=Q(20128,100000);p=Q(436,100000);a=Q(837,1000000);r=Q(20001,20000)
    u=Q(200225,10**6);b=Q(8232,10000)
    assert b/4 <= u*Q(103,100)
    z,e=powers(2,b,50)
    assert (z[1,0]+e)/(2*z[0,0])<u
    assert c<=Q(9926,10000)
    c=Q(9926,10000)
    assert 5*t*c<1 and 5*t>1
    C=max(C,Q(1));D=max(C,D)
    S,S0,J,shortmass,Mrest,M,P,total=estimate(t,c,C,ww,d,D)
    print('joint costs',*[float(v) for v in (S,S0,J,shortmass,Mrest,M,P,total)],flush=True)
    assert P<p and (p-28*t**6)*upper_exp(p)/3<a
    assert 0<=S<=Q(125892,10**6) and S0<=Q(334451,10**8)
    assert J<=Q(3701,10**8) and Q(49594,10**6)<=shortmass<=Q(49595,10**6)
    assert 0<=Mrest<=Q(12356,10**7) and 0<=M<=Q(78011,10**7)
    assert sum(v*t**k for k,v in short_join()[1].items() if k<=10)>Q(327,100000)
    assert S>=Q(327,100000)
    assert u*r*upper_exp(p+a)<t
    assert u*Q(10002,10000)*(1+p+a)>t
    paths=30*t*(1+C*5*t/(1-5*t*c))
    assert paths<9900 and S<Q(1,5)
    assert 5*Q(2083,10000)*c>1
    b0=Q(85,100)
    m0,e0=powers(2,b0,50)
    assert (m0[1,0]+e0)/(2*m0[0,0])<Q(20639,100000)
    assert b0/4<=Q(103,100)*Q(20639,100000)
    assert 5*(b0/4)*(1+b0**2/12)*(1-b0**2/8)*c>1
    # Diagnostic only. these two scalar tests alone do not control the walks.
    assert Q(20639,100000)*Q(10001,10000)*upper_exp(Q(88,10000))<Q(2083,10000)
    assert (Q(7,1000)-28*Q(2083,10000)**6)*upper_exp(Q(7,1000))/3<Q(18,10000)
    ordinary,neutral,joint,aux=short_join()
    assert neutral[6]==48 and neutral[8]<2 and joint[8]<8
    assert all(2*sum(T[h,n][0] for h in pr)*5**n>=ordinary[n] for pr,T,_,_ in [inputs()] for n in ordinary)
    def ceiling(v):return -((-v.numerator*10**12)//v.denominator)
    return dict(obstruction=obstruction(),open_paths=open_control(),extended=ww,ordinary=ordinary,neutral={k:str(v) for k,v in neutral.items()},
                pairs={k:str(v) for k,v in joint.items()},pending=sorted((*k,v) for k,v in aux.items()),
                upper12={k:ceiling(v) for k,v in zip('c C d D S S0 J small Mrest M P total paths'.split(),
                    (c,C,d,D,S,S0,J,shortmass,Mrest,M,P,total,paths))},hexagons=hexagons())
if __name__=='__main__':print(run2())
