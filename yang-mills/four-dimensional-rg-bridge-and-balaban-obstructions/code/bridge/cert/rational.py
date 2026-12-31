"""Independent checks using only Python integers and rational arithmetic."""
from fractions import Fraction as Q
import re
def ball(s):
    a,b,p=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s).groups())
    assert a<=b
    return Q(a,10**p),Q(b,10**p)
def fields(line):
    return {k:ball(v) for k,v in re.findall(r'(\w+)=(\[-?\d+,-?\d+\]e-\d+)',line)}
def ratio(g,x,N=80):
    # r_k = I_{k+1}/I_k = x/(2(k+1)+x*r_{k+1}). Start with [0,1].
    assert 0<x<=60
    a,b=Q(0),Q(1)
    for k in range(N-1,g-1,-1):
        a,b=x/(2*(k+1)+x*b),x/(2*(k+1)+x*a)
    return a,b

# Rational witness and Bessel continued fraction.
# Direct second variation. Use quaternion products, without adjoints or rotation matrices.
def mul(p,q):
    a,b,c,d=p
    e,f,g,h=q
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def star(q):
    a,b,c,d=q
    return a,-b,-c,-d
def blockcheck():
    # angle = 2 atan(129/1000) < .257 by the alternating series.
    r=Q(129,1000)
    assert 2*(r-r**3/3+r**5/5)<Q(257,1000)
    u=((1-r*r)/(1+r*r),0,0,2*r/(1+r*r))
    one=(1,0,0,0)
    dirs=[(0,1,0,0),(0,0,1,0)]
    links={};idx={}
    for i in [1,2,4,8]:
        for x in range(16):
            if x&i:continue
            q=one
            for _ in range((x&(i-1)).bit_count()):q=mul(q,u)
            links[x,i]=q
            if q!=one:idx[x,i]=len(idx)
    assert len(links)==32 and len(idx)==17
    H=[[Q(0) for _ in range(34)] for _ in range(34)]
    count=0
    for i in [1,2,4,8]:
        for j in [1,2,4,8]:
            if i>=j:continue
            for x in range(16):
                if x&(i|j):continue
                count+=1
                word=[(x,i),(x+i,j),(x+j,i),(x,j)]
                def product(changes):
                    p=one
                    for a,k in enumerate(word):
                        z=links[k]
                        if a in changes:z=mul(dirs[changes[a]],z)
                        p=mul(p,z if a<2 else star(z))
                    return p
                assert product({})==u
                for a,k in enumerate(word):
                    if k not in idx:continue
                    for c in range(2):
                        v=2*idx[k]+c
                        H[v][v]+=u[0]
                        for b in range(a):
                            if word[b] not in idx:continue
                            for d in range(2):
                                w=2*idx[word[b]]+d
                                h=product({a:c,b:d})[0]
                                H[v][w]-=h
                                H[w][v]-=h
    assert count==24
    for i in range(34):
        a=H[i][i]
        if a<0:return i
        assert a>0
        for j in range(i+1,34):
            if not H[j][i]:continue
            b=H[j][i]/a
            for k in range(j,34):H[k][j]-=H[k][i]*b
    raise AssertionError('No negative pivot')


from itertools import combinations,product
from collections import defaultdict, Counter

def cubes():
    # 96 positive plaquettes with 64 different directed bonds.
    E=defaultdict(list)
    P=[]
    for i,j in combinations(range(4),2):
        for x in range(16):
            word=[4*x+i,4*(x^(1<<i))+j,4*(x^(1<<j))+i,4*x+j]
            for e in word:E[e].append(len(P))
            P.append(sum(1<<e for e in word))
    assert len(E)==64 and all(len(v)==6 for v in E.values())
    result=set()
    def grow(A,b):
        if not b:
            result.add(tuple(sorted(A)))
            return
        if len(A)==6:return
        for p in E[(b&-b).bit_length()-1]:
            if p not in A:grow(A+[p],b^P[p])
    for i,p in enumerate(P):grow([i],p)
    planes=set()
    sides=list(combinations(range(4),2))
    def tile(i,j,x):return 16*sides.index((i,j))+x
    def kept(p):
        i,j=sides[p//16]
        return not ((p%16) & ~(1<<i | 1<<j))
    for k,(i,j) in enumerate(sides):
        for x in range(16):
            if x&(1<<i|1<<j):continue
            planes.add(tuple(sorted(tile(i,j,x+a*(1<<i)+b*(1<<j)) for a,b in product(range(2),repeat=2))))
    walls=set()
    for dims in combinations(range(4),3):
        for x in range(16):
            faces=[]
            for i,j in combinations(dims,2):
                k,=set(dims)-{i,j}
                faces.extend([tile(i,j,x),tile(i,j,x^(1<<k))])
            walls.add(tuple(sorted(faces)))
    assert len(planes)==24 and len(walls)==64 and planes|walls==result
    twist={0,4,8,12}
    signature=lambda C:Counter((sum(map(kept,s)),len(twist.intersection(s))%2) for s in C)
    assert signature(planes)=={(4,1):1,(0,1):3,(4,0):5,(0,0):15}
    assert signature(walls)=={(0,0):32,(3,0):32}
    # All other supports of total label <=6 have a singly used link,
    # except changes of the labels on a plane, ruled out by orthogonality.
    for a,b in combinations(P,2):assert (a&b).bit_count()<=2
    for a,b,c in combinations(P,3):assert (a&~(b|c)) or (b&~(a|c)) or (c&~(a|b))
    for p in planes:
        touched=0
        for i in p:touched|=P[i]
        assert all(P[i]&~touched for i in range(96) if i not in p)
    print('Closed binary supports through degree six and integer-label exclusion OK')

def slides(n):
    v=list(product(range(n),repeat=4))
    def plus(x,i):return x[:i]+((x[i]+1)%n,)+x[i+1:]
    words={(x,i,j):{(x,i),(plus(x,i),j),(plus(x,j),i),(x,j)}
           for x in v for i,j in combinations(range(4),2)}
    for a,b in product(range(n),repeat=2):
        for k in (0,1):
            t=[a,b]
            t[k]=(t[k]+1)%n
            flips={(x,1-k) for x in v if x[:2]==tuple(t)}
            change={p for p,w in words.items() if len(flips&w)%2}
            target={(x,0,1) for x in v if x[:2] in ((a,b),tuple(t))}
            assert change==target
    groups=Counter()
    for x,i,j in words:
        y=tuple(a if k in (i,j) else a//2 for k,a in enumerate(x))
        groups[y,i,j]+=1
    assert set(groups.values())=={4}
    print('All neighboring stack moves and transverse quartets at side',n)

def envelope():
    # For n>=257, 16 (20^n/n!)^4 < (0.4)^n / (3(n+1)!).
    import math
    n=257
    assert 48*(n+1)*20**(4*n)*5**n < 2**n*math.factorial(n)**3
    assert 20**4*5*(n+2)<2*(n+1)**4
    assert (n+1)**2 * 20**(4*n) < 5**n*math.factorial(n)**3
    assert 20**4*(n+2)**2<5*(n+1)**5
    print('All-label tail and initial envelopes by integers OK')

def run():
    cubes()
    for n in (2,4,6):slides(n)
    envelope()
    print('Unconstrained counterexample, rational negative pivot',blockcheck()+1)
