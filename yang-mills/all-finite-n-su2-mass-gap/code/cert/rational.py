"""elementary-invariant and conditional Gaussian verification.
The integer search is optional. Only exact checked witnesses enter the proof.
"""
from functools import lru_cache as memo
from fractions import Fraction as Q
from math import comb, factorial, prod
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def rise(n,j):return prod(range(n,n+2*j,2))

@memo(None)
def minor(n,j):
    # Condition on two rows. L is their squared area, R their squared length.
    # Generating function for the third-row contribution:
    # (1-2Rt)^(-(n-2)/2) (1-2Rt+4Lt^2)^(-1/2)
    result=0
    for p in range(j+1):
        for q in range((j-p)//2+1):
            b=j-p-2*q
            c=comb(j,p)*(-1)**q*comb(2*q,q)*factorial(j-p)//factorial(b)
            result+=c*rise(n-1+2*q,b)*rise(n,p+q)*rise(n-1,p+q)*rise(2*n+4*(p+q),b)
    return result

def polys(n):
    from collections import Counter
    t=[{}, {(1,0,0):1}, {(2,0,0):1,(0,1,0):-2}, {(3,0,0):1,(1,1,0):-3,(0,0,1):3}]
    for a in range(4,15):
        p=Counter()
        for u in range(3):
            for e,c in t[a-u-1].items():
                k=list(e);k[u]+=1;p[tuple(k)]+=(-1)**u*c
        t.append(p)
    @memo(None)
    def moment(i,j,k):
        return rise(3*n+4*j+6*k,i)*rise(n,k)*rise(n-1,k)*rise(n-2,k)*minor(n+2*k,j)
    @memo(None)
    def pair(a,b):
        # Fischer contraction with harmonic projection on the flavour variable.
        from collections import Counter
        out=Counter()
        def put(c,*idx):
            poly={(0,0,0):c}
            for h in idx:
                r=Counter()
                for (i,j,k),v in poly.items():
                    for (l,m,q),u in t[h].items():r[i+l,j+m,k+q]+=v*u
                poly=r
            out.update(poly)
        if not a:put(1)
        elif len(a)==1:
            i,j=a[0],b[0]
            put(n,i+j);put(-1,i,j)
        else:
            i,j=a;k,l=b
            scale=(n+2)*(n+4)
            put(4*scale,i+k,j+l);put(4*scale,i+l,j+k);put(16*scale,i+j+k+l)
            def trace(i,j):return [(1,[i],j),(1,[j],i),(4,[],i+j)]
            for c,f,r in trace(i,j):
                for d,g,h in trace(k,l):
                    put(-4*(n+2)*c*d,*f,*g,r+h)
            for c,f in [(1,[i,j]),(2,[i+j])]:
                for d,g in [(1,[k,l]),(2,[k+l])]:put(8*c*d,*f,*g)
        return [(p,c) for p,c in out.items() if c]
    @memo(None)
    def dot(i,j,k,a,b):
        return sum(c*moment(i+x,j+y,k+z) for (x,y,z),c in pair(a,b))
    def inner(u,v):
        i,j,k,a=u;l,m,r,b=v
        return dot(i+l,j+m,k+r,min(a,b),max(a,b))
    return inner

def basis(n,rep,s):
    labels=[()]
    if rep:labels=[(i,) for i in range(1,min(4,n))]
    if rep==4:labels=[x+y for x in labels for y in labels if x<=y]
    return [(u,j,k,a) for h in range(s+1) for a in labels
            for k in range(1 if n==2 else h//3+1) for j in range(h//2+1)
            if (u:=h-2*j-3*k-sum(a))>=0]

def action(n,width,x,v):
    # J on the standard normal scale in the S,U,D basis.
    i,j,k,a=v
    w=Q(width,100);L=Q(9*n,8)+Q(x,1000)
    out={}
    def add(c,u=i,t=j,r=k,l=a):
        if not c or 0 in l:return
        g=(u,t,r,tuple(sorted(l)))
        assert min(u,t,r)>=0
        out[g]=out.get(g,0)+c
    add(w*(Q(3*n,2)+2*(i+2*j+3*k+sum(a)))-L)
    add(-w/4,i+1);add(1/(8*(n-1)*w*w),i,j+1)
    add(-w*i*(6*n+4*(i-1)+16*j+24*k),i-1)
    add(-w*j*(4*(n-1)+4*(j-1)+16*k),i+1,j-1)
    add(-w*12*j*(j-1),i,j-2,k+1)
    add(-w*k*(2*(n-2)+4*(k-1)),i,j+1,k-1)
    for t,b in enumerate(a):
        l=a[:t]+a[t+1:]
        def mark(c,h,u=i,y=j,z=k):add(-w*c,u,y,z,l+(h,))
        if b==2:mark(2*n+16,1)
        if b==3:mark(4*n+30,2);mark(6,1,i+1)
        mark(8*b*i,b,i-1)
        mark(8*b*j,b,i+1,j-1);mark(-8*b*j,b+1,i,j-1)
        if b==1:
            mark(8*k,3,i,j,k-1);mark(-8*k,2,i+1,j,k-1);mark(8*k,1,i,j+1,k-1)
        else:mark(8*b*k,b-1)
    if len(a)==2:
        b,c=a
        for p in range(b):
            for q in range(c):add(-8*w,i,j,k,(b-p+q,c-1-q+p))
    return {p:c for p,c in out.items() if c}

def matrices(n,width,x,rep,s,deg):
    from math import lcm
    B=basis(n,rep,s);m=len(B)
    inner=polys(n)
    h=[action(n,width,x,v) for v in B]
    scale=lcm(10000,*(c.denominator for p in h for c in p.values()))
    h=[[(v,int(c*scale)) for v,c in p.items()] for p in h]
    G=[[inner(u,v) for u in B] for v in B]
    H=[[sum(c*inner(t,v) for t,c in p) for v in B] for p in h]
    assert all(H[i][j]==H[j][i] for i in range(m) for j in range(i))
    M=[[sum(c*d*inner(u,v) for u,c in p for v,d in q) for q in h[:i+1]] for i,p in enumerate(h)]
    return G,H,M,scale,len(basis(n,rep,deg))

def pencil(n,w,x,g,d,deg,rep,s,upper):
    G,H,M,scale,k=matrices(n,w,x,rep,s,deg)
    m=len(G)
    # Schur complement of the low Gram block by positive integral congruences.
    R=[[M[i][j]-scale//1000*d*H[i][j] for j in range(i+1)] for i in range(m)]
    T=[row[:k] for row in H]
    P=[row[:k] for row in G[:k]]
    last=1
    for a in range(k):
        u=P[a][a]
        assert u>0
        def step(v,b,c):
            y,r=divmod(u*v-b*c,last)
            assert not r
            return y
        R=[[step(v,T[i][a],T[j][a]) for j,v in enumerate(row)] for i,row in enumerate(R)]
        T=[[step(v,t[a],P[a][j]) if j>a else 0 for j,v in enumerate(t)] for t in T]
        P=[[step(v,p[a],P[a][j]) if j>a else 0 for j,v in enumerate(p)] for p in P]
        last=u
    yield 'res',R,k-int(rep==0)
    def combine(A,B,c):return [[a+c*B[i][j] for j,a in enumerate(row[:i+1])] for i,row in enumerate(A)]
    if not rep:yield 'ground',combine(H,G,scale//1000*(x+g)),1
    if upper:
        if not rep:yield 'temple',combine(M,H,scale//10000*(10*x+upper)),1
        else:yield 'upper',combine(H,G,scale//10000*(10*x-upper)),1

def proposals(A,count):
    # Search only. Scaled integer elimination, then truncate candidate vectors.
    m=len(A);D=1<<400
    a=[[u*D for u in row] for row in A]
    ans=[]
    for i in range(m):
        p=a[i][i]
        if p<0:
            v=[0]*m;v[i]=D
            for j in range(i-1,-1,-1):
                v[j]=-sum(v[k]*a[k][j] for k in range(j+1,i+1))//a[j][j]
            shift=max(abs(t) for t in v).bit_length()-150
            ans.append([t>>shift for t in v])
            if len(ans)==count:break
        assert p
        for j in range(i+1,m):
            c=a[j][i]*D//p
            for k in range(i+1,j+1):a[j][k]-=c*a[k][i]//D
    return ans

def negative(A,V):
    # Exact on the supplied integer vectors, independent of proposal generation.
    m=len(A)
    assert all(len(v)==m for v in V)
    cols=[[sum(t*A[max(i,j)][min(i,j)] for j,t in enumerate(v) if t) for i in range(m)] for v in V]
    P=[[sum(a*b for a,b in zip(u,col)) for u in V] for col in cols]
    for i in range(len(P)):
        p=P[i][i]
        assert p<0
        for j in range(i+1,len(P)):
            for k in range(i+1,len(P)):P[j][k]=(-p)*P[j][k]+P[i][j]*P[i][k]

def run(row,create,fp,verbose=False):
    n,w,x,g,d,deg,s,t,u,low,high=row
    for rep,order,up in [(0,s,low),(2,t,high),(4,u,0)]:
        if not order:continue
        for tag,A,count in pencil(n,w,x,g,d,deg,rep,order,up):
            if create:
                V=proposals(A,count)
                if verbose:print(n,w,x,d,rep,order,tag,len(A),len(V),count,flush=True)
                if len(V)!=count:
                    if verbose:continue
                    raise ValueError((n,rep,tag,len(V),count))
                if fp:
                    for v in V:print(*v,file=fp)
            else:V=[list(map(int,fp.readline().split())) for _ in range(count)]
            negative(A,V)
if __name__=='__main__':
    import sys
    create=sys.argv[1:]==['--generate']
    path=ROOT/'cert'
    with (path/'witnesses').open('w' if create else 'r') as fp:
        for line in (path/'trials').read_text().splitlines():
            row=list(map(int,line.split()))
            if len(row)==11:
                run(row,create,fp)
                if row[0] in (2,3,4,10,60):print('exact forms through',row[0],flush=True)
        if not create:assert fp.read()==''
