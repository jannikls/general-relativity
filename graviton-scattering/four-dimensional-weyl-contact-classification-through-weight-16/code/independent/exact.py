if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
"""Independent linear algebra and signed radix evaluation of the polarized graph."""
import itertools as it
import math
from collections import Counter
if not __debug__: raise SystemExit('enable assertions')
primes=[1000000007,1000000009,998244353,1000003,2147483647]
for p in primes: assert all(p%d for d in range(2,math.isqrt(p)+1))
def eliminate(matrix,p=None):
    """Return rank and signed final minor. With a modulus, use unit pivot elimination."""
    a=[[x%p if p else x for x in r] for r in matrix]
    if not a: return 0,1
    n,m=len(a),len(a[0])
    h=0
    prev=det=1
    for j in range(m):
        k=next((k for k in range(h,n) if a[k][j]),None)
        if k is None: continue
        if k!=h:
            a[h],a[k]=a[k],a[h]
            det=-det
        row=a[h]
        u=row[j]
        if p:
            det=det*u%p
            g=pow(u,-1,p)
        for i in range(h+1,n):
            x=a[i][j]
            if p and not x: continue
            if p: x=x*g%p
            for l in range(j+1,m):
                y=a[i][l]
                if not y and (not x or not row[l]): continue
                if p: a[i][l]=(y-x*row[l])%p
                else:
                    v,r=divmod(y*u-x*row[l],prev)
                    assert not r
                    a[i][l]=v
        h+=1
        prev=u
        if h==n: break
    return h,(det if p else det*prev) if h==min(n,m) else 0
def checkmat(a):
    rank,d=eliminate(a)
    assert rank==len(a)
    for p in primes:
        r,v=eliminate(a,p)
        assert r<=rank
        if a and len(a)==len(a[0]): assert v==d%p
    return d
def validate(G,w,m,b):
    for pair in G:
        degree=[]
        assert len(pair)==2 and sum(map(len,pair))==w
        assert all(0<=i<m and 0<=j<m and i!=j for side in pair for i,j in side)
        for i in range(m):
            l,r=[sum(i in e for e in side) for side in pair]
            assert l-r==(4 if i<m-b else -4)
            degree.append(min(l,r))
        assert sum(degree)==w-2*m
        yield degree
def wedge(a,b): return a[0]*b[1]-a[1]*b[0]
def aligned(soft):
    return max(sum(all(wedge(i,j)==0 for i,j in zip(x,y)) for y in soft) for x in soft)
def coefficient(G,w,m,b,soft,bits,deg,dual=False,regular=False):
    assert set(bits)<={0,1} and len(bits)==len(soft)+2==m and sum(bits)==m-b
    e=deg-(-4 if dual else 4)*(bits[0]-bits[1])
    assert 0<=e<=w
    L,T=zip(*soft)
    if dual: L,T=T,L
    U,V=[[-sum(x[a]*y[j] for x,y in zip(L,T)) for j in (0,1)] for a in (0,1)]
    if regular: assert wedge(U,V) and all(any(x) for x in (*L,*T))
    def brackets(t):
        X=[(1,0),(-t,1),*L]
        Y=[tuple(a+t*b for a,b in zip(U,V)),V,*T]
        assert all(sum(x[i]*y[j] for x,y in zip(X,Y))==0 for i,j in it.product(range(2),repeat=2))
        return [[[wedge(i,j) for j in a] for i in a] for a in ((Y,X) if dual else (X,Y))]
    # From values at 0 and 1 bound the l1 norm of each affine factor.
    z,o=brackets(0),brackets(1)
    H=max(abs(x)+abs(y-x) for f,g in zip(z,o) for r,s in zip(f,g) for x,y in zip(r,s))
    bound=math.factorial(m-b)*math.factorial(b)*H**w
    stride=bound.bit_length()+2
    B=1<<stride
    A,C=brackets(B)
    ans=[0]*len(G)
    for pos in it.permutations([i for i in range(m) if bits[i]]):
        for neg in it.permutations([i for i in range(m) if not bits[i]]):
            a=pos+neg
            for j,(g,h) in enumerate(G):
                v=1
                for l,r in g:
                    v*=A[a[l]][a[r]]
                    if not v: break
                if v:
                    for l,r in h: v*=C[a[l]][a[r]]
                ans[j]+=v
    # Lower powers amount to less than 1/2 after scaling. Round before reducing.
    def read(x):
        if e: x=(x+(1<<(stride*e-1)))>>(stride*e)
        return (x+B//2)%B-B//2
    return list(map(read,ans))
def blocks(g,m=8):
    result=[]
    for chir,side in zip('+-',g):
        adj=Counter(tuple(sorted(e)) for e in side)
        todo=set(it.chain.from_iterable(adj))
        while todo:
            i=min(todo)
            comp={i}.union(*(e for e in adj if i in e))
            assert len(comp) in (2,3) and comp<=todo
            for pair in it.combinations(sorted(comp),2):
                k=adj.pop(pair)
                assert k==4//(len(comp)-1)
            todo-=comp
            result.append(('I' if len(comp)==2 else 'J')+chir)
        assert not adj
    assert sum(2 if s[0]=='I' else 3 for s in result)==m
    return result
