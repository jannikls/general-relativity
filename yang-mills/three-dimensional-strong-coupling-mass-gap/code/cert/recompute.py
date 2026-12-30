"""Recompute the numerical certificates using exact arithmetic."""
import sys,json,math
from collections import defaultdict
from pathlib import Path
from fractions import Fraction as Q
from math import comb as C
from controls import powers,dim,logtest,readball
def upper_exp(z):
    assert 0<z<1
    return sum(z**i/math.factorial(i) for i in range(10))+z**10/math.factorial(10)/(1-z/11)
def planar():
    lines=Path('logs/bridge256.log').read_text().splitlines()
    assert lines[:-1]==Path('logs/bridge512.log').read_text().splitlines()[:-1]
    result={}
    for n,b in [(2,Q(1362,1000)),(3,Q(2))]:
        a,err=powers(n,b,85)
        assert err<Q(1,10**70)
        z=a[0,0];seen=set()
        for row in lines:
            if row.startswith('rep %d '%n):
                _,_,p,q,d,c,t=row.split();p,q,d=map(int,(p,q,d))
                assert (p,q) not in seen and d==dim(n,p,q)
                seen.add((p,q))
                for field,v in [(c,a[p,q]/z),(t,a[p,q]/z/d)]:
                    l,h=readball(field)
                    assert l<=v<=h and h-l<=Q(2,10**50)
        assert seen==set(a)
        row,=[r for r in lines if r.startswith('2D %d '%n)]
        l,h=readball(row.split()[-1])
        q=Q(int(a[1,0]*10**60/(n*z)),10**60)
        sig=logtest(q)
        assert l+Q(1,10**57)<sig<h-Q(1,10**57) and h-l==Q(1,10**45)
        result[n]=row.split()[-1]
    print('Independent normalized characters and planar 45-place intervals OK',flush=True)
    return result
def box(shape):
    cubes=list(product(*(range(n) for n in shape)))
    faces={};boundary=[];edges=defaultdict(dict)
    for x in cubes:
        cell={}
        for i in range(3):
            a,b=(i+1)%3,(i+2)%3
            for side in range(2):
                y=mov(x,i,side)
                f=faces.setdefault((y,i),len(faces))
                cell[f]=2*side-1
                for e,t in zip(square(y,a,b),(1,1,-1,-1)):edges[e][f]=t
        boundary.append(cell)
    masks=[sum(1<<j for j in row) for row in edges.values()]
    masks.sort(key=int.bit_count)
    def connected(s):
        p=s&-s
        while True:
            old=p
            for m in masks:
                if p&m:p|=s&m
            if old==p:return p==s
    def counts(S):return dict(sorted(Counter(s.bit_count() for s in S if s and connected(s)).items()))
    valid=set()
    for s in range(1<<len(faces)):
        for mask in masks:
            if (mask&s).bit_count()==1:break
        else:valid.add(s)
    out=dict(faces=len(faces),connected=counts(valid),all_including_empty=len(valid))
    # Independent charged check. Reconstruct the coefficients from top faces.
    for n in (2,3):
        cycles=[]
        for c in product(range(n),repeat=len(cubes)):
            q=[sum(t*w.get(j,0) for t,w in zip(c,boundary))%n for j in range(len(faces))]
            assert all(sum(t*q[j] for j,t in e.items())%n==0 for e in edges.values())
            assert all(q[faces[mov(x,2,1),2]]==t for x,t in zip(cubes,c))
            s=sum(1<<i for i,t in enumerate(q) if t)
            assert s in valid
            cycles.append(s)
        out['Z'+str(n)]=counts(cycles)
    return out

def constants():
    # Machin and alternating rational bounds, independent of Arb.
    def angle(x):
        v=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(56))
        return v,v+x**113/113
    a,b=angle(Q(1,5));c,d=angle(Q(1,239))
    l,u=16*a-4*d,16*b-4*c
    data={s[1]:readball(s[2]) for s in map(str.split,Path('logs/bridge256.log').read_text().splitlines()) if s[0]=='value'}
    for name,q,k in [('KKN2',Q(3,8),2),('KKN3',1,2),('kinetic',1,1)]:
        lo,hi=data[name]
        assert lo**k<q/u<q/l<hi**k and hi-lo==Q(1,10**50)
    lo,hi=data["KKN_rel_Teper"]
    assert (1+lo)**2*Q(3353,10000)**2<3/(8*u)<3/(8*l)<(1+hi)**2*Q(3353,10000)**2
from joint import *
from cubes import brute,disks
from verify3 import verify3
def two():
    geometry()
    hist=Counter()
    for v in reps:
        L=nb(v)
        words=list(loops(v,6))
        neutral=[p for p,q in words if not parity_set(q)]
        assert len(neutral)==8 and all(len(set(p))==6 for p in neutral)
        assert all(len(set(q))==4 for p,q in words if len(p)==4)
        for A in combinations(L,2):
            assert sum(p[1] in A and p[-1] not in A for p in neutral)>=2
            hist[sum(p[1] in A or p[-1] in A for p in neutral)//2]+=1
    assert hist=={3:48,4:24}
    for d in labels:
        R=repairs(d)
        for u in squares(d):
            assert sum(len(p)==4 for p,w in R[u])==1
    t=Q(329,1000)
    P,V,T,M,Mr,X,D,T2=load(t)
    p=Q(3619,100000);a=Q(451,100000);h=Q(2911,100000)
    assert P<p and V<Q(1302,100000) and T<Q(419,1000) and T2<Q(18,1000)
    assert D<Q(3105,100000)<h*(1+p+h+(p+h)**2/2)
    assert V*upper_exp(p)/3<a
    assert Q(3169,10000)*Q(10002,10000)*upper_exp((p+h)/2+a)<t
    assert Q(3169,10000)*Q(10004,10000)*(1+(p+h)/2+a+((p+h)/2+a)**2/2)>t
    assert 20*t/(1-3*t)<510
    assert memory()[1]*3*t<1
    return dict(hexagons=dict(hist),W=inputs()[-1],loads=list(map(str,[P,V,T,M,Mr,X,D,T2])))
def slab():
    rows=[]
    for line in Path('logs/slab256.log').read_text().splitlines()[:-1]:
        name,w,b,k,n,j,*data=line.split()
        assert name=='grid' and int(k)==(int(b)+1)//2
        B,E,R,p,x,g,a,c,d,err=map(readball,data)
        assert B[0]>1 and E[0]>0 and R[1]<Q(1,10**11) and 0<p[0]<p[1]<1
        assert err[1]<Q(1,10**10)
        assert 0<g[0]<=x[1]**(2*int(k)) and x[0]**(2*int(k))<=g[1]<Q(1,10**5)
        assert all(0<u<v for u,v in [a,c,d])
        assert max(a[1],d[1])+c[1]<Q(44,10000)
        assert c[0]**2<=a[1]*d[1]
        rows.append((int(w),int(b)))
    assert rows==list(product((1,2),(2,3,4,6,8)))
    sizes=[]
    for line in Path('logs/gaussian256.log').read_text().splitlines()[:-1]:
        _,w,h,gap,r,*d=line.split()
        d=list(map(readball,d))
        assert len(d)==int(w)*int(h) and readball(gap)[0]>0
        assert sum(u**2 for u,v in d)<=1<=sum(v**2 for u,v in d)
        assert all(u>0 for u,v in d) and readball(r)[1]<Q(17,10)
        sizes.append((int(w),int(h)))
    assert len(set(sizes))==10
    return sizes
def run():
    assert __debug__
    import starcheck
    starcheck.run()
    from barrier import check_barriers
    constants()
    check_barriers()
    Z=dict(planar=planar(),boxes=[box((a,b,1)) for a,b in [(1,1),(2,1),(2,2)]],
           direct=[brute(n) for n in (2,3)],disks=[disks(n,b) for n,b in [(2,Q(1362,1000)),(3,Q(2))]],
           grids=slab(),SU2=two(),SU3=verify3())
    z=json.dumps(Z,indent=2)+'\n'
    p=Path('logs/results.json')
    assert p.read_text()==z
    print('Exact comparisons OK')
if __name__=='__main__':run()
