"""Build integral fourth-coefficient witnesses and compare the finite-plane test."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import csv, json, random
from itertools import product, permutations
from collections import Counter
from math import gcd
from pathlib import Path
import flint
from flint import fmpz_poly as Poly, fmpz_mat as Mat
flint.ctx.threads=1
K=Poly([0,1])
OUT=Path('data')

def rank(rows):
    return Mat(rows).rank() if rows else 0

def blocks(n,i):
    # A two-vertex contraction I or a three-vertex contraction J.
    if n==0: yield ()
    if n>=2:
        for rest in blocks(n-2,i+2):
            yield ((i,i+1),)*4+rest
    if n>=3 and n%3==0:
        yield tuple(edge for j in range(i,i+n,3)
                    for edge in ((j,j+1),(j,j+2),(j+1,j+2)) for _ in range(2))

def match(seq,rng):
    seq=list(seq)
    edges=[]
    while sum(seq):
        M=max(seq)
        if 2*M>sum(seq):return None
        i=rng.choice([k for k,t in enumerate(seq) if t==M])
        j=rng.choice([k for k,t in enumerate(seq) if k!=i and t])
        edges.append(tuple(sorted((i,j))))
        seq[i]-=1
        seq[j]-=1
    return tuple(sorted(edges))

def candidates(a,b,d,rng):
    if not d:
        yield from product(blocks(a,0),blocks(b,a))
        return
    seen=set()
    for _ in range(10000):
        allocation=[0]*(a+b)
        for _ in range(d//2):
            for i in rng.sample(range(a+b),2): allocation[i]+=1
        pair=tuple(match([x+4*((i>=a)==s) for i,x in enumerate(allocation)],rng)
                   for s in (False,True))
        if None not in pair and pair not in seen:
            seen.add(pair)
            yield pair

def orbit(G,a,b):
    # Encode the two antisymmetric tables consecutively, combine identical words.
    m=a+b
    terms=Counter()
    for p,q in product(permutations(range(a)),permutations(range(a,m))):
        perm=p+q
        word=[]
        s=1
        for k,edges in enumerate(G):
            for i,j in edges:
                x,y=perm[i],perm[j]
                if x>y:x,y,s=y,x,-s
                word.append((m*k+x)*m+y)
        terms[tuple(sorted(word))]+=s
    return [(v,t) for t,v in terms.items() if v]

def at(terms,tab):
    result=Poly([])
    for v,word in terms:
        for i in word:
            if not tab[i]: break
            v=v*tab[i]
        else:result+=v
    return result

def det(x,y):return x[0]*y[1]-x[1]*y[0]

def sample(m,c,rng):
    pool=[(x,y) for x,y in product(range(-3,4),repeat=2) if x or y]
    while True:
        x,y=rng.choices(pool,k=2)
        soft=[(x,tuple(t*z for z in y)) for t in rng.choices((-2,-1,1,2),k=c)]
        soft.extend(rng.choices(pool,k=2) for _ in range(m-2-c))
        u,v=[tuple(-sum(x[i]*y[j] for x,y in soft) for j in range(2)) for i in range(2)]
        if det(u,v):return soft

def table(soft,sign,K=K):
    u,v=[tuple(-sum(x[i]*y[j] for x,y in soft) for j in range(2)) for i in range(2)]
    pts=[((1,0),(u[0]+K*v[0],u[1]+K*v[1])),((-K,1),v)]+list(soft)
    assert all(sum(x[i]*y[j] for x,y in pts)==0 for i,j in product(range(2),repeat=2))
    seq=[pt for h in (1,0) for z,pt in zip(sign,pts) if z==h]
    return [det(x[k],y[k]) for k in (0,1) for x in seq for y in seq]

def signs(a,b,c):
    weak=a+b-c-2
    for i,j in ((1,0),(1,1),(0,0),(0,1)):
        for t in range(c+1):
            u=a-i-j-t
            if 0<=u<=weak:
                yield [i,j]+[1]*t+[0]*(c-t)+[1]*u+[0]*(weak-u)

def pick_fourth(w,a,b,n,rng):
    m=a+b
    h=next(signs(a,b,0))
    j=4-4*(h[0]-h[1])
    soft=[sample(m,0,rng) for _ in range(n+5)]
    tabs=[table(s,h) for s in soft]
    cols=[]; graphs=[]; orbs=[]
    for g in candidates(a,b,w-2*m,rng):
        orb=orbit(g,a,b)
        if not orb:continue
        col=[int(at(orb,t)[j]) for t in tabs]
        if rank(cols+[col])>len(cols):
            graphs.append(g);cols.append(col);orbs.append(orb)
            if len(cols)==n:break
    assert len(cols)==n,(w,m,b,n,len(cols))
    rows=[];tags=[]
    for s,col in zip(soft,zip(*cols)):
        if rank(rows+[list(col)])>len(rows):
            rows.append(list(col));tags.append([s,h,0,4])
    return graphs,orbs,screen(rows,tags)

def screen(rows,tags):
    return dict(rows=rows,tags=tags,det=str(Mat(rows).det()) if rows and len(rows)==len(rows[0]) else None)

def plane(w,a,b,orbs,rng):
    m=a+b
    n=len(orbs)
    rows=[];tags=[]
    def extend(c,lower,target):
        if len(rows)>=target:return
        for _ in range(n+3):
            for sign in signs(a,b,c):
                s=sample(m,c,rng)
                t=table(s,sign)
                vals=[at(o,t) for o in orbs]
                shift=4*(sign[0]-sign[1])
                for e in range(max(p.degree() for p in vals),-1,-1):
                    if e+shift<lower:break
                    row=[int(v[e]) for v in vals]
                    if any(row) and rank(rows+[row])>len(rows):
                        rows.append(row);tags.append([s,sign,c,e+shift])
                        if len(rows)>=target:return
    # Lower witnesses only. The upper bounds for the two exceptional families
    # are proved separately. No sampling plateau is treated as an upper bound.
    limit=n
    if w==16 and (m,b)==(7,0):limit=1
    if m==8:limit=int(b%2==0)
    for c in range(max(m-4,1),0,-1):
        extend(c,m-c,limit)
        if len(rows)==limit:break
    assert len(rows)==limit,(w,m,b,limit,len(rows))
    old=len(rows)
    if old<n:
        # Keep *three* free weak legs. Only change the cutoff from 5 to 4.
        extend(m-5,4,n)
        assert all(t[3]==4 for t in tags[old:])
    assert len(rows)==n,(m,b,old,len(rows))
    result=screen(rows,tags)
    result["old"]=old
    if old<n:
        Z,r=Mat(rows[:old] or [[0]*n]).nullspace()
        result["null"]=[]
        for j in range(r):
            x=[int(Z[i,j]) for i in range(n)]
            result["null"].append([v//gcd(*x) for v in x])
    return result

def main():
    print('python-flint',flint.__version__,'threads',flint.ctx.threads,flush=True)
    records=[]
    for line in csv.DictReader(open(OUT/'counts.tsv'),delimiter='\t'):
        w,m,_,a,b,*_,n=map(int,line.values())
        if m<4 or a<b or n==0:continue
        seed=160000+w*1000+m*10+b
        rng=random.Random(seed)
        graphs,orbs,fourth=pick_fourth(w,a,b,n,rng)
        stronger=plane(w,a,b,orbs,rng)
        assert int(fourth['det']) and int(stronger['det'])
        print(w,m,b,n,'fourth',len(fourth['rows']),'plane',stronger['old'],
              'augmented',len(stronger['rows']),flush=True)
        records.append(dict(w=w,m=m,b=b,n=n,seed=seed,graphs=graphs,fourth=fourth,augmented=stronger))
    (OUT/'screens.json').write_text(json.dumps(records,separators=(',',':'))+'\n')
    print('OK',len(records),'representatives')
if __name__=='__main__':main()
