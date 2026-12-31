"""On-shell BCFW polynomials over Z. No packed digits or modular pivots."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import json,sys,random,itertools,collections,math
from functools import lru_cache
import flint
from flint import fmpz_mat,fmpz_poly as Poly
flint.ctx.threads=1
def rank(rows):
    return int(fmpz_mat(rows).rank()) if rows else 0
def primitive(row):
    d=math.gcd(*row) or 1
    return [v//d for v in row]
def graph(deg,r):
    d=list(deg);out=[]
    while sum(d):
        t=sum(d)//2
        if max(d)>t:return None
        i=r.choice([j for j in range(len(d)) if d[j]==max(d)])
        if d[i]==t and d.count(t)==2:
            j=next(j for j in range(len(d)) if j!=i and d[j]==t)
        else:
            j=r.choice([j for j in range(len(d)) if j!=i and d[j]])
        d[i]-=1;d[j]-=1;out.append((min(i,j),max(i,j)))
    return tuple(sorted(out))
def pure(a,b):
    def factors(k,start):
        for j in range(k//3+1):
            if (k-3*j)%2:continue
            u=start; g=[]
            for _ in range((k-3*j)//2):
                g+=[(u,u+1)]*4;u+=2
            for _ in range(j):
                g+=[(u,u+1),(u+1,u+2),(u,u+2)]*2;u+=3
            yield tuple(sorted(g))
    yield from itertools.product(factors(a,0),factors(b,a))
def candidate(a,b,N,r):
    if N==0:
        yield from pure(a,b);return
    n=a+b
    for _ in range(50000):
        d=[0]*n
        for i in range(N//2):
            x,y=r.sample(range(n),2);d[x]+=1;d[y]+=1
        g=graph([v+4*(i<a) for i,v in enumerate(d)],r)
        s=graph([v+4*(i>=a) for i,v in enumerate(d)],r)
        if g is not None and s is not None:yield (g,s)
def orbit(G,a,b):
    n=a+b
    result=collections.Counter()
    for p,q in itertools.product(itertools.permutations(range(a)),itertools.permutations(range(a,n))):
        t=p+q;sign=1;word=[]
        for j,g in enumerate(G):
            for x,y in g:
                i,k=t[x],t[y]
                if i>k:i,k=k,i;sign=-sign
                word.append(j*n*n+i*n+k)
        result[tuple(sorted(word))]+=sign
    return [(word,m) for word,m in result.items() if m]
def value(O,tab):
    result=0
    for word,t in O:
        for i in word:
            z=tab[i]
            if not z:break
            t=t*z
        else:result+=t
    return result
def point(n,c,r):
    def vec():
        return (r.randint(-6,6),r.randint(-6,6))
    while True:
        l,t=vec(),vec()
        soft=[]
        for _ in range(c):
            z=r.choice([-4,-3,-2,-1,1,2,3,4]);soft.append((l,(z*t[0],z*t[1])))
        soft += [(vec(),vec()) for _ in range(n-2-c)]
        if all(any(u) and any(v) for u,v in soft) and any(sum(u[1]*v[j] for u,v in soft) for j in [0,1]):return soft
def table(soft,a,b,signs,K):
    n=a+b
    t0,t1=[tuple(-sum(x[i]*y[j] for x,y in soft) for j in range(2)) for i in range(2)]
    hard=[((1,0),tuple(t0[i]+K*t1[i] for i in range(2))),((-K,1),t1)]
    points=hard+list(soft)
    for i,j in itertools.product(range(2),repeat=2):
        assert sum(u[i]*v[j] for u,v in points)==0
    assert sum(signs)==a
    points=[p for _,p in sorted(zip(signs,points),key=lambda x:-x[0])]
    def br(l,t):return l[0]*t[1]-l[1]*t[0]
    return [br(u[k],v[k]) for k in (0,1) for u in points for v in points]
def types(a,b,c):
    m=a+b-2-c
    for i,j,cp in itertools.product((1,0),(1,0),range(c+1)):
        mp=a-i-j-cp
        if 0<=mp<=m:yield [i,j]+[1]*cp+[0]*(c-cp)+[1]*mp+[0]*(m-mp)
def make_basis(w,n,b,D,seed):
    a=n-b;r=random.Random(seed)
    pts=[point(n,1,r) for i in range(D+4)]
    extra=random.Random(seed+811)
    pts.extend(point(n,1,extra) for _ in range(12))
    tables=[table(p,a,b,[1]*a+[0]*b,0) for p in pts]
    basis=[];orbs=[];cols=[];known=set()
    for g in candidate(a,b,w-2*n,r):
        if g in known:continue
        known.add(g)
        O=orbit(g,a,b)
        if not O:continue
        col=[int(value(O,t)) for t in tables]
        if rank(cols+[col])>len(cols):
            basis.append(g);orbs.append(O);cols.append(col)
            if len(cols)==D:break
        assert len(known)<3000,(w,n,b,len(cols),D)
    assert len(cols)==D,(w,n,b,len(cols),D)
    return basis,orbs,pts,list(map(list,zip(*cols)))
def minor(rows,tags):
    M=[];T=[]
    for row,t in zip(rows,tags):
        if rank(M+[row])>len(M):M.append(row);T.append(t)
    return dict(rows=M,tags=T,det=str(fmpz_mat(M).det()) if M and len(M)==len(M[0]) else None)
def certify(w,n,b,D,seed):
    a=n-b;key=(w,n,b)
    basis,O,pts,G=make_basis(w,n,b,D,seed)
    data=dict(key=key,D=D,seed=seed,graphs=basis,generic=minor(G,pts))
    assert data['generic']['det'] and int(data['generic']['det'])
    rows=[];tags=[];counts=[];r=random.Random(seed+1)
    wall=(w,n,b)==(16,7,0) or (w==16 and n==8)
    target=D-(1 if (w,n,b)==(16,7,0) else (sum(1 for g in basis if sum(len(set(f)) for f in g)==7) if n==8 else 0))
    K=Poly([0,1]); old=[]; oldtags=[]
    for c in range(1,n-2):
        m=n-c-2
        if n==8 and m>2:continue
        start=len(rows);md=-999
        for rep in range(D+4):
            for signs in types(a,b,c):
                soft=point(n,c,r)
                tab=table(soft,a,b,signs,K)
                vals=[Poly(value(o,tab)) for o in O]
                shift=4*(signs[0]-signs[1])
                top=max(v.degree() for v in vals)
                if top<0:continue
                md=max(md,top+shift)
                for j in range(top,-1,-1):
                    d=j+shift
                    if d<m+2 and (w!=14 or c!=1 or d<5):break
                    row=[int(v[j]) for v in vals]
                    if any(row):
                        t=[soft,signs,d]
                        if d>=m+2:rows.append(row);tags.append(t)
                        if c==1 and w==14 and d>=5:old.append(row);oldtags.append(t)
            if rank(rows)>=target and (w!=14 or c!=1 or rep>=D+1):break
        counts.append([c,m,md,rank(rows[start:]),rank(rows)])
        if rank(rows)==D:break
    R=rank(rows)
    print(key,'D',D,'rank',R,'legacy14',rank(old) if w==14 else '-',counts,flush=True)
    data.update(growth=minor(rows,tags),tests=counts)
    if w==14:data['legacy']=minor(old,oldtags)
    assert R==target,(key,D,target,R)
    if wall:
        ker,z=fmpz_mat(rows or [[0]*D]).nullspace()
        data['null']=[primitive([int(ker[i,j]) for i in range(D)]) for j in range(z)]
        assert D-R==z
    return data
if __name__=='__main__':
    seed=int(sys.argv[1])
    print('flint',flint.__version__,'seed',seed)
    for w,n,row in json.load(open('chars.json')):
        if w==18 and n not in [4,5]:continue
        for b,D in enumerate(row[:n//2+1]):
            if not D:continue
            result=certify(w,n,b,D,100000*seed+1000*w+10*n+b)
            with open(f'm{w}_{n}_{b}.json','w') as f:json.dump(result,f,separators=(',',':'))
    print('COMPLETE')
