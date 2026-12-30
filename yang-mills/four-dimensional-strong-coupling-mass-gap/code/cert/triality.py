"""Wilson envelopes using the representation ring of SU(3)."""
from controls import powers,dim
from fractions import Fraction as Q
from math import comb, lcm, factorial
from collections import defaultdict
from functools import lru_cache
from itertools import product
U=10**14
def up(a,b):return -(-a//b)
def step(s,sgn):
    t=defaultdict(int)
    for (p,q),v in s.items():
        for i,j in [(p+sgn,q),(p-sgn,q+sgn),(p,q-sgn)]:
            if min(i,j)>=0:t[i,j]+=v
    return t
def configs(k):
    return [(i,j,k-i-j) for i in range(k+1) for j in range(k+1-i)]
@lru_cache(None)
def kernel(milli,L=60):
    b=Q(milli,1000); n=14
    series=[powers(3,b*j,L,n+6) for j in range(7)]
    R=[a for a,e in series]
    D=lcm(*(x.denominator for v in R for x in v.values()))
    R=[{r:int(x*D) for r,x in v.items()} for v in R]
    z=R[1][0,0];g=R[1][1,0]
    # [exp(b w)/Z - 1]^k ; normalized by the degree L partition lower bound.
    # Work to degree n+6-k after k multiplications.
    raw={}
    for k in range(7):
        raw[0,0,k]={r:sum(comb(k,j)*(-z)**(k-j)*D**j*R[j].get(r,0) for j in range(k+1)) for r in R[1]}
        for i,j,h in configs(k):
            if i+j:
                v=step(raw[i-1,j,h] if i else raw[i,j-1,h],1 if i else -1)
                raw[i,j,h]={r:x*g for r,x in v.items() if sum(r)<=n+6-k}
    # interval errors for F^k times i+j fundamentals (each multiplied by g)
    E={}; W={}; G=Q(g,z)
    mass=sum(b**k/factorial(k) for k in range(L+1))+series[1][1]
    assert G*3<1 and 1<mass*D/z<4 and milli<=1400
    for k in range(7):
        E[k]=sum(comb(k,j)*series[j][1] for j in range(k+1))
        for i,j,h in configs(k):
            # G is truncated at degree L. H contains any remaining fundamental mass.
            # Add an error for the missing part in each positive G factor.
            # Keeping the leakage in the H majorant is conservative.
            poly=[(comb(h,a)*comb(h-a,c)*(-1)**(a+c),raw[i+a,j+c,h-a-c])
                  for a in range(h+1) for c in range(h-a+1)]
            err=sum(abs(t)*E[h-a-c] for a in range(h+1) for c in range(h-a+1) for t in [comb(h,a)*comb(h-a,c)])
            base=z**k*D
            val=[0]*6; covered=0; size=0
            for r in R[1]:
                if sum(r)>n:continue
                d=dim(3,*r); size+=d
                v=sum(t*a.get(r,0) for t,a in poly)
                covered+=d*v
                e={ (0,0):0,(1,0):1,(0,1):2 }.get(r,3+(r[0]-r[1])%3)
                val[e]=max(val[e],Q(v,d*base))
            rest=(3*G)**(i+j)*(mass*D/z-1-6*G)**h-Q(covered,base)+size*err
            assert rest>=0
            for l in range(3,6):val[l]=max(val[l],rest/dim(3,n+1,0)**2)
            # Omitted G portions cost at most 2^-100 in dimension norm.
            assert 6*series[1][1]*4**5<Q(1,2**100)
            W[i,j,h]=[a+err+Q(1,2**100) for a in val]
    return W
def table(b,x):
    res={}
    for (i,j,h),v in kernel(b).items():
        k=i+j+h
        def zero(e):
            if k<=1:return e<3 if h else e!=i+2*j
            if h==0:return (i-j)%3!=e%3
            return h==1 and i+j==1 and e==0
        res[i,j,h]=[0 if zero(e) else up((a*U*Q(x,1000)**k).numerator,(a*U*Q(x,1000)**k).denominator) for e,a in enumerate(v)]
    res[0,0,0][0]=U
    return res
if __name__=='__main__':
    import sys
    for b in map(int,sys.argv[1:]):
        w=table(b,1020)
        for k in range(7):
            print(b,k,[sum(comb(k,i)*comb(k-i,j)*w[i,j,h][e] for i,j,h in configs(k))/U for e in range(6)])
