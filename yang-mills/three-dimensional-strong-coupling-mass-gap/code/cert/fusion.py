from controls import *
from itertools import product,combinations_with_replacement as cwr
from math import comb,lcm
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
def kernel(milli,L=85):
    b=Q(milli,1000); n=14
    series=[powers(3,b*j,L,n+4) for j in range(5)]
    R=[a for a,e in series]
    D=lcm(*(x.denominator for v in R for x in v.values()))
    R=[{r:int(x*D) for r,x in v.items()} for v in R]
    z=R[1][0,0];g=R[1][1,0]
    raw={}
    for k in range(5):
        raw[0,0,k]={r:sum(comb(k,j)*(-z)**(k-j)*D**j*R[j].get(r,0) for j in range(k+1)) for r in R[1]}
        for i,j,h in configs(k):
            if i+j:
                v=step(raw[i-1,j,h] if i else raw[i,j-1,h],1 if i else -1)
                raw[i,j,h]={r:x*g for r,x in v.items() if sum(r)<=n+4-k}
    W={}
    for k in range(5):
        for i,j,h in configs(k):
            poly=[(comb(h,a)*comb(h-a,c)*(-1)**(a+c),raw[i+a,j+c,h-a-c])
                  for a in range(h+1) for c in range(h-a+1)]
            base=z**k*D
            val=[0]*9
            for r in R[1]:
                if sum(r)>n:continue
                d=dim(3,*r)
                v=sum(t*a.get(r,0) for t,a in poly)
                e={(0,0):0,(1,0):1,(0,1):2,(1,1):3,(0,2):4,(2,0):5}.get(r,6+(r[0]-r[1])%3)
                val[e]=max(val[e],Q(v,d*base))
            W[i,j,h]=val
    return W
def table(b,x):
    return {k:[up((a*U*Q(x,1000)**sum(k)).numerator,(a*U*Q(x,1000)**sum(k)).denominator) for a in v] for k,v in kernel(b).items()}
def tail(w,p,h,q):
    for j in range(1,4):
        for e in [1,3]:
            opts=[(1,p[3],p[3],h[3],1)]
            for i in range(j,4):
                opts.extend([(p[i-1],q,p[i-1],p[i-1],p[i]),(p[i-1],p[i-1],q,p[i-1],p[i])])
                if i>j or e==3 or j==3:opts.append((h[i-1],p[i-1],p[i-1],q,h[i]))
            best=0
            for profile in cwr(opts,j if j<3 else 2):
                V={(0,0,0):1}
                den=1*(p if e==1 else h)[j]
                for a,b,c,d,D in profile+(opts[0],)*(1 if j==3 else 0):
                    T=Counter();den*=D
                    for (l,m,n),z in V.items():
                        T[l,m,n]+=a*z;T[l+1,m,n]+=b*z;T[l,m+1,n]+=c*z;T[l,m,n+1]+=d*z
                    V=T
                val=max(sum(y*w[k][E] for k,y in V.items()) for E in ([1] if e==1 else [3,4,5,6,7,8]))
                best=max(best,val/den)
            yield best
