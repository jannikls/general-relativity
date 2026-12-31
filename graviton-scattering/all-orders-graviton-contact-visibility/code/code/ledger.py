"""Burnside sum over permutation conjugacy classes with decorated cycles.
Evaluate the two SL2 invariant functionals using separate 1-variable convolutions."""
from collections import Counter
from math import factorial, prod
from functools import lru_cache
import itertools

def parts(n,lo=1):
    if n==0:
        yield ()
    for k in range(lo,n+1):
        for other in parts(n-k,k):
            yield (k,)+other

def size(c):
    return factorial(sum(c))//prod(i**k*factorial(k) for i,k in Counter(c).items())

@lru_cache(None)
def trivial(chars):
    # coeff at weight 0 minus coeff at weight 2. A length-L cycle
    # traces one copy of the spin character with every exponent scaled by L.
    a=[1]
    for L,v in chars:
        b=[0]*(len(a)+L*v)
        for i,x in enumerate(a):
            if x:
                for j in range(0,L*v+1,L):
                    b[i+j]+=x
        a=b
    i=len(a)//2
    return 0 if len(a)%2==0 else a[i]-(a[i+1] if i+1<len(a) else 0)

def decorated(c,budget):
    if not c:
        if not budget:yield (),()
        return
    L=c[0]
    for r in range(budget//abs(L)+1):
        for x,y in decorated(c[1:],budget-abs(L)*r):
            yield x+((abs(L),r+4*(L>0)),),y+((abs(L),r+4*(L<0)),)

def project(m,h,d):
    ext=[[(0,0)],[(1,1)],[(2,0),(0,2)],[(1,1)],[(0,0)]]
    coeff=[]
    for j in range(min(4,d)+1):
        num=0
        for plus,minus in itertools.product(parts(h),parts(m-h)):
            cycles=plus+tuple(-i for i in minus)
            value=0
            for x,y in decorated(cycles,d-j):
                for a,b in ext[j]:
                    value+=trivial(tuple(sorted(x+((1,a),))))*trivial(tuple(sorted(y+((1,b),))))
            num+=size(plus)*size(minus)*value
        v,rem=divmod(num,factorial(h)*factorial(m-h))
        if rem:raise ValueError("nonintegral Burnside projection")
        coeff.append(v*(-1)**j)
    return coeff+[0]*(5-len(coeff))

ledger={}
out={}
for m,maxweight in [(4,16),(5,16),(6,16),(7,20),(8,20)]:
    for w in range(2*m,maxweight+1,2):
        N=0
        for h in range((m+1)//2,m+1):
            components=project(m,h,w-2*m)
            dim=sum(components)
            if dim<0:raise ValueError("negative count")
            ledger[m,h,w-2*m]=dim
            N+=(2-(m==2*h))*dim
            print('ROW',m,h,w-2*m,*components,'=',dim)
        out[m,w]=N
        print('CELL',m,w,N)
print('totals',len(ledger),sum(x!=0 for x in ledger.values()),sum(out.values()))
# Compare only AFTER the calculation.
def compare(rows):
    if len(rows)!=len(ledger) or {tuple(a[:3]):a[3] for a in rows}!=ledger:raise ValueError("mismatch")
compare([list(map(int,s.split())) for s in open('logs/dimensions.txt')])
for host in ('B','A'):
    base=[];fc=[]
    for line in open('logs/'+host+'.det'):
        z=line.split()
        if z[0]=='ALL': continue
        if len(z)!=11 or z[5]!='det_mod' or z[9]!='det_Z':raise ValueError("format")
        for p,a in zip((1000003,1000033,1000037),z[6:9]):
            if not int(z[10])%p==int(a)!=0:raise ValueError("residue")
        (base if z[0]=='base' else fc).append(list(map(int,z[1:5])))
    compare(base+[list(k)+[v] for k,v in ledger.items() if not v])
    if sorted(fc)!=sorted(x for x in base if x[0]==6 and not x[2]):raise ValueError("products")
    print(host,'original certificate cross-check OK')
