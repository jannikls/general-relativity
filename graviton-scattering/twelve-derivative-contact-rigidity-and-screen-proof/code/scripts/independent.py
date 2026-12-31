"""Input consists of JSON column definitions and signed witness data.
No generator imports. Cycle-index averaging, forward differences, multilinear polarization."""
import json, random
from pathlib import Path
from itertools import product, permutations, combinations
from functools import cache
from math import factorial, prod
from collections import Counter, defaultdict
from flint import fmpz_mat, fmpz_mpoly_ctx
if not __debug__: raise SystemExit('requires assertions')
rng=random.Random(20771389)
def require(cond,*detail):
    if not cond: raise ValueError(detail)
# Conjugacy classes of the actual small symmetric groups. Each cycle contributes
# one trace, with all weights and the derivative count scaled by its length.
@cache
def classes(m):
    dist=Counter()
    for p in permutations(range(m)):
        seen=set(); ls=[]
        for i in p:
            if i in seen: continue
            j=i; length=0
            while j not in seen:
                seen.add(j); length+=1; j=p[j]
            ls.append(length)
        dist[tuple(sorted(ls))]+=1
    return dist
@cache
def su(cycles):
    # SU(2) singlet projection also works for virtual characters.
    a=Counter({0:1})
    for length,degree in cycles:
        t=Counter()
        for x,m in a.items():
            for j in range(degree+1):
                t[x+length*(2*j-degree)]+=m
        a=t
    return a[0]-a[2]
def assign(cycles,free):
    if not cycles:
        if free==0:yield (),()
        return
    l,side=cycles[0]
    for j in range(1+free//l):
        for x,y in assign(cycles[1:],free-l*j):
            yield ((l,j+4*(side==0)),)+x,((l,j+4*(side==1)),)+y
def count(a,b,N):
    exterior=[[(0,0)],[(1,1)],[(0,2),(2,0)],[(1,1)],[(0,0)]]
    num=0
    for A,m in classes(a).items():
        for B,t in classes(b).items():
            cycles=[(l,0) for l in A]+[(l,1) for l in B]
            for i,parts in enumerate(exterior[:N+1]):
                for x,y in assign(cycles,N-i):
                    for j,k in parts:
                        num+=(-1)**i*m*t*su(tuple(sorted(x+((1,j),))))*su(tuple(sorted(y+((1,k),))))
    den=factorial(a)*factorial(b)
    require(num%den==0)
    return num//den
def wedge(x,y):return x[0]*y[1]-y[0]*x[1]
def choose_point(q,kind):
    def v():return (rng.randrange(1,10),rng.randrange(-9,10))
    S=[]
    for i in range(q):
        u=v()
        t={'free':v(),'stationary':u,'cross':u if i<3 else (-u[1],u[0])}[kind]
        S.append((u,t))
    return S
def lines(S,x,standard=False):
    # General oriented hard frame with determinant one. Cramer's rule.
    u,v=((1,0),(0,1)) if standard else ((1,1),(1,2))
    t=tuple(v[j]+x*u[j] for j in range(2))
    def solve(d):return tuple(sum(wedge(l,d)*r[j] for l,r in S) for j in range(2))
    L=[(u,tuple(-z for z in solve(t))),(t,solve(u))]+list(S)
    require(all(sum(l[i]*r[j] for l,r in L)==0 for i,j in product(range(2),repeat=2)))
    return L
@cache
def compiled(g,h):
    # Polynomial function of a table of brackets. Keep all signed orientations.
    p=[i for i,t in enumerate(h) if t==1];q=[i for i,t in enumerate(h) if t==-1]
    n=len(h); bins=Counter()
    for a,b in product(permutations(p),permutations(q)):
        ids=a+b
        bins[tuple(sorted((side*n+ids[i])*n+ids[j] for side,i,j in g))]+=1
    return tuple(bins.items())
def evaluate(G,h,L):
    tbl=[wedge(a[t],b[t]) for t in (0,1) for a in L for b in L]
    return [sum(c*prod(tbl[i] for i in e) for e,c in compiled(g,h)) for g in G]
def growth(ev,offset,ceiling):
    # Recover all ordinary coefficients on positive abscissae by Newton forward
    # differences. Verify the zero next difference and exact divisibility.
    m=ceiling-offset
    dif=[ev(x) for x in range(2,m+4)]
    out=[[0]*len(dif[0]) for _ in range(m+1)]
    pol=[1]
    for j in range(m+1):
        for col,x in enumerate(dif[0]):
            c,res=divmod(x,factorial(j))
            require(not res,'nonintegral')
            for i,p in enumerate(pol):out[i][col]+=c*p
        pol=[v-(2+j)*w for v,w in zip([0]+pol,pol+[0])]
        dif=[[v-u for u,v in zip(a,b)] for a,b in zip(dif,dif[1:])]
    require(not any(dif[0]),'degree overflow')
    return {i+offset:r for i,r in enumerate(out)}
def rank(rows):return fmpz_mat(rows).rank() if rows else 0
def hard(a,b):
    for i,j in product((1,-1),repeat=2):
        c=(i==1)+(j==1)
        if c<=a and 2-c<=b: yield (i,j)+(1,)*(a-c)+(-1,)*(b-2+c)
reconstructed={}
def record(name,rows,columns):
    if not rows:return
    matrix=[[row[i] for i in columns] for row in rows]
    require(name not in reconstructed and len(matrix)==len(columns))
    reconstructed[name]=matrix
def witness(w,n,b,z,G,N):
    a=n-b
    h=(1,)*a+(-1,)*b
    pts,idx,data=z['independent']
    for k in idx:
        s,x=pts[k]
        require(evaluate(G,h,lines(s,x,True))==[row[k] for row in data])
    require(rank([[row[k] for k in idx] for row in data])==len(G))
    record(f'{w}_{n}_{b}_basis',data,idx)
    rows=0; done={}
    for tag,((labels,which,mat),null,_) in z['cuts'].items():
        require(len(labels)==len(mat)==rank(mat)==len(which))
        require(len(mat)+rank(null)==len(G))
        record(f'{w}_{n}_{b}_{tag}',mat,which)
        for (s,h,d),row in zip(labels,mat):
            require(d>=int(tag[4:]) and h.count(1)==a and h.count(-1)==b)
            if tag.startswith('stat'): require(all(l==r for l,r in s))
            key=str((s,h))
            if key not in done:
                done[key]=growth(lambda x:evaluate(G,tuple(h),lines(s,x,True)),2*(h[0]-h[1]),4+N)
            require(done[key][d]==row,w,n,b,tag)
            rows+=1
    return len(idx),rows
def universal(G,n):
    # Dense open chart with independent dotted soft data, undotted first component
    # fixed by little-group rescaling. No stationary restriction.
    ring=fmpz_mpoly_ctx.get(tuple('z'+str(i) for i in range(1+3*(n-2))))
    x,*v=ring.gens()
    S=[((1,v[i]),(v[i+1],v[i+2])) for i in range(0,len(v),3)]
    p=evaluate(G,(1,)*n,lines(S,x))
    tests=[p[0]+4*p[1]] if n==5 else p
    for t in tests:
        hist=Counter(e[0] for e,c in t.terms())
        print('symbolic free all-plus',n,sorted(hist.items()))
        require(max(hist)==4)
def contacts():
    groups=defaultdict(Counter); nblocks=0; ne=nr=0
    for w in (8,10,12,14,16):
        for n in range(4,1+(5 if w==16 else w//2)):
            for b in range(1+n//2):
                z=json.loads(Path(f'evidence/block_{w}_{n}_{b}.json').read_text())
                a=n-b; N=w-2*n; D=(w+6)//4
                G=tuple(tuple(map(tuple,g)) for g in z['G'])
                size=count(a,b,N)
                require((z['w'],z['n'],z['b'],z['r'])==(w,n,b,size) and len(G)==size)
                for g in G:
                    require(len(g)==w)
                    e=[0]*n
                    for t,i,j in g:
                        require(0<=i<n and 0<=j<n and i!=j and t in (0,1))
                        e[i]+=(-1)**t;e[j]+=(-1)**t
                    require(e==[4]*a+[-4]*b)
                ng,nr0=witness(w,n,b,z,G,N)
                ne+=ng;nr+=nr0;nblocks+=1
                cuts={n,4,D}; output={}
                for kind in ('stationary','free'):
                    rows={k:[] for k in cuts}
                    for trial in range(12 if size else 0):
                        S=choose_point(n-2,kind)
                        for h in hard(a,b):
                            g=growth(lambda x:evaluate(G,h,lines(S,x)),2*(h[0]-h[1]),N+4)
                            for k in cuts:rows[k].extend(r for d,r in g.items() if d>=k and any(r))
                        if all(rank(rows[k])==size or k>N+4 for k in cuts):break
                    output[kind]={k:rank(rows[k]) for k in cuts}
                    require(output[kind][4]==size)
                    if w==14 and b==0 and n==5:
                        v=fmpz_mat(rows[D]).nullspace()
                        require(v[1]==1 and v[0][0,0]!=0 and v[0][1,0]==4*v[0][0,0] and v[0][2,0]==0)
                        print('fresh kernel',kind,[1,4,0])
                    for k in cuts:
                        tag=('stat' if kind=='stationary' else 'free')+str(k)
                        if tag in z['cuts']:require(output[kind][k]==len(z['cuts'][tag][0][2]),w,n,b,k)
                if w==14 and b==0 and n in (5,6):universal(G,n)
                require(output['stationary'][D]==output['free'][D])
                print('block',w,n,b,'char',size,'D',D,output)
                for k,v in zip(('dim','strict','base'),(size,output['stationary'][D],output['stationary'][n])):
                    groups[w,n][k]+=(1+(a!=b))*v
    print('independent source totals',nblocks,ne,nr)
    require((nblocks,ne,nr)==(39,64,127))
    for k,t in groups.items():print('sector',k,dict(t))
    for w in (8,10,12,14,'through14','five'):
        total=sum((t for (i,j),t in groups.items() if i==w or (w=='through14' and i<=14) or (w=='five' and j==5)),Counter())
        print('total',w,dict(total))
contacts()
def polar(V,j):
    # Extract the coefficient linear in every leg from a power of the
    # pair or triangle invariant by inclusion-exclusion on the Boolean cube.
    n=len(V); r=n//j
    e={sum(1<<i for i in c):prod(wedge(V[i],V[k])**(4 if j==2 else 2) for i,k in combinations(c,2)) for c in combinations(range(n),j)}
    t=sum((-1)**(n-mask.bit_count())*sum(a for m,a in e.items() if mask&m==m)**r for mask in range(1<<n))
    q,rem=divmod(t,factorial(r));require(not rem)
    return q
def volumes(L):
    P=[[a*b for a in l for b in r] for l,r in L]
    return [int(fmpz_mat(list(t)).det()) for t in combinations(P,4)]
def six(L,h):
    F=prod(volumes(L))
    v=[0]*7
    if F:
        X=[l for (l,r),s in zip(L,h) if s==1]
        Y=[r for (l,r),s in zip(L,h) if s==-1]
        if len(X)==6 or len(Y)==6:
            i=0 if X else 5
            v[i:i+2]=[F*polar(X or Y,j) for j in (2,3)]
        if len(X) in (2,3,4):
            j=2+len(X)%2
            v[len(Y)]=F*polar(X,j)*polar(Y,j)
    return v
def check_volumes():
    data=json.loads(Path('evidence/volumes.json').read_text())
    total=0
    for kind,z in data.items():
        seen=set();memo={}
        for d,(labels,idx,M) in z['ranks'].items():
            require(len(labels)==len(M)==rank(M))
            record('F_'+kind+'_'+d,M,idx)
            for (S,h,p),r in zip(labels,M):
                key=str((S,h))
                if key not in memo:
                    memo[key]=growth(lambda x:six(lines(S,x,True),h),2*(h[0]-h[1]),18)
                require(memo[key][p]==r and p>=int(d))
                seen.add((key,p))
        total+=len(seen)
        print('volume witnesses',kind,len(seen))
    require(total==30); print('distinct volume rows',total)
    S,h,V,f,_=data['cross']['example']
    L=lines(S,1,True)
    require(volumes(L)==V and prod(V)==f)
    for i,subset in enumerate(combinations(L,4)):
        record('vol_'+str(i),[[a*b for a in l for b in r] for l,r in subset],range(4))
    require(all(prod(volumes(p))==f for p in permutations(L)))
    print('cross 720 permutations, volumes',V)
    for kind in ('free','cross','stationary','two planes','pp'):
        pool={i:[] for i in (6,16,17,18)}
        for j in range(4):
            for h in product((1,-1),repeat=6):
                if h.count(1) in (1,5):continue
                if kind in ('two planes','pp'):
                    axes=[(1,3)]*2+[(2,-1)]*2
                    S=[]
                    for u,t,(l,r) in zip(axes,h[2:],choose_point(4,'free')):
                        v=(-u[1],u[0])
                        S.append((u,v) if kind=='two planes' else ((u,r) if t==1 else (l,v)))
                else:S=choose_point(4,kind)
                vals=growth(lambda x:six(lines(S,x),h),2*(h[0]-h[1]),18)
                for k,bag in pool.items():
                    bag.extend(r for p,r in vals.items() if p>=k and any(r))
        ranks=[rank(rows) for rows in pool.values()]
        print('fresh six',kind,list(zip(pool,ranks)))
        require(ranks=={'free':[7]*4,'cross':[7]*4,'stationary':[0]*4,'two planes':[0]*4,'pp':[7,7,5,5]}[kind])
        if ranks[-1]==7:
            basis=[]
            for row in pool[18]:
                if rank(basis+[row])>len(basis):basis.append(row)
                if len(basis)==7:break
            print('fresh signed degree-18 determinant',fmpz_mat(basis).det())
check_volumes()
require(len(reconstructed)==118)
with open('evidence/minors.txt') as cert:
    for line in cert:
        name,dim,ref=line.split()
        mat=reconstructed.pop(name)
        require(len(mat)==int(dim) and fmpz_mat(mat).det()==int(ref)!=0)
        for row in mat:require(list(map(int,next(cert).split()))==row)
require(not reconstructed)
print('PASS independent binding of all 118 signed submatrices to re-evaluated witness entries')
