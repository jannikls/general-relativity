if not __debug__: raise SystemExit(90)
"""The replay random stream is part of the test specification. Independently contract
the two index colors as oriented chains and cycles in Q[z,z^-1]. No four-vector matrices."""
from random import Random
from itertools import permutations, product
from flint import fmpq as Q,ctx
if ctx.threads!=1 or not __debug__: raise SystemExit(90)
g=Random(5)
def rational(): return Q(g.randint(1,7)*g.choice((-1,1)),g.randint(1,4))
def point(): return rational(),rational()
def soft(s):
    if s=='F': return (1,0),(0,rational())
    if s=='B': return (0,rational()),(1,0)
    if s=='U': return (1,0),point()
    return point(),point()
def ports(m,r):
    derivatives=[(g.randrange(m),2,j) for j in range(2*r)]
    bag=list(product(range(m),range(2),range(2)))+derivatives
    ordered=g.random()<0.7
    while True:
        g.shuffle(bag)
        if ordered: bag.sort(key=lambda i:i[1]==2)
        if all(a[1]==2 or a[:2]!=b[:2] for a,b in zip(bag[::2],bag[1::2])):
            return dict(zip(bag,[bag[i^1] for i in range(len(bag))]))
def det(a,b): return a[0]*b[1]-a[1]*b[0]
def close(a,b,softlegs,fixed=False):
    # Constant hard minor. Expand angular spinors in a Laurent basis, then solve dotted conservation.
    L=[{0:a},{0:b}] if fixed else [{1:a},{1:a,-1:b}]
    def solve(v,sign):
        return {k:tuple(sign*sum(det(w,e)*f[j] for e,f in softlegs)/Q(det(a,b)) for j in (0,1))
                for k,w in v.items()}
    T=[solve(L[1],1),solve(L[0],-1)]
    for e,f in softlegs: L.append({0:e}); T.append({0:f})
    B={}
    for col,group in enumerate([L,T]):
        for i,j in product(range(len(L)),repeat=2):
            v={}
            for k,x in group[i].items():
                for h,y in group[j].items(): v[k+h]=v.get(k+h,0)+det(x,y)
            B[col,i,j]={k:c for k,c in v.items() if c}
    return B
def product_poly(x,y):
    v={}
    for i,a in x.items():
        for j,b in y.items(): v[i+j]=v.get(i+j,0)+a*b
    return v
def contract(pair,helicity,B):
    total={}
    for perm in permutations(range(len(helicity))):
        out={0:Q(1)}
        for color in [0,1]:
            # Edges are inverse epsilon, internal vertices are signed epsilon.
            # A chain gives a bracket and a closed cycle gives trace(identity).
            unused=set(pair)
            def end(node): return node[1]==2 or helicity[perm[node[0]]]==color
            for start in sorted(pair,key=lambda v:not end(v)):
                if start not in unused: continue
                cur=start; sign=1
                while True:
                    right=pair[cur]
                    # Both colors must use the SAME orientation for each skew edge.
                    if cur>right: sign=-sign
                    unused.remove(cur); unused.remove(right)
                    if end(right):
                        out=product_poly(out,B[color,perm[start[0]],perm[right[0]]])
                        sign*=-1
                        break
                    a,t,h=right
                    sign*=(-1)**h
                    cur=a,t,1-h
                    if cur==start:
                        sign*=2
                        break
                if not out: break
                out={k:v*sign for k,v in out.items()}
            if not out: break
        for k,v in out.items(): total[k]=total.get(k,0)+v
    return {k:v for k,v in total.items() if v}
values=open("laurent.txt","w")
allcount=hits=0
def run(label,r,hel,B,n,target,pp=None):
    global allcount,hits
    powers=[]
    for j in range(1,n+1):
        m=ports(len(hel),r)
        res=contract(m,hel,B)
        print("SAMPLE",allcount+1,*[sum(v*Q(t)**k for k,v in res.items()) for t in [*range(1,10+4*r),2**40]],file=values)
        if pp is not None and contract(m,hel,pp): raise ArithmeticError("pp nonzero")
        if any(t%2 or abs(t)>8+4*r for t in res): raise ArithmeticError("tail")
        if res: powers.append(max(res)//2)
        # The certificate compares at z=2**40. Here we retain the leading coefficient.
        print("draw",allcount+1,label,r,j,"top",max(res)//2 if res else "zero","leading",res[max(res)] if res else 0)
        allcount+=1
    if powers!=target or not res: raise ArithmeticError((label,r,powers))
    print("DEGREES",label,r,n,powers)
    hits+=len(powers)
for label,letters,h,batches in [('mixed','FB',(0,1,0,1),[(32,[4]*8),(58,[5]*8),(43,[5,6,5,5,6,6,6,6])]),
                              ('chiral','GG',(0,0,0,0),[(89,[4]*6),(32,[4]*6),(72,[6,6,4,4,4,4]),(69,[6]*6)])]:
    for r,(n,goal) in enumerate(batches):
        run(label,r,h,close(point(),point(),[soft(i) for i in letters]),n,goal)
g.seed(5)
samples=[([soft(i) for i in letters],[soft('G') for _ in letters]) for letters in ['UUU','UBB','UUB']]
for (pp,cr),n,h in zip(samples,[9,10,14],[(0,)*5,(0,1,0,1,1),(0,1,0,0,1)]):
    fixed=close(point(),point(),pp,True)
    run('five',0,h,close(point(),point(),cr),n,[4]*4,fixed)
if (allcount,hits)!=(428,60): raise ArithmeticError()
print("INDEPENDENT LAURENT PASS",allcount,hits)
values.close()
