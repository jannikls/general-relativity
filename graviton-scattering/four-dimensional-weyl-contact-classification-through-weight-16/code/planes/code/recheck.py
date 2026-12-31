"""Stand-alone verifier using integer evaluations, uncompressed permutations and Newton differences."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from itertools import permutations,product
from math import prod,factorial
import json
from flint import fmpz_mat,ctx
ctx.threads=1
def determinant(rows):
    a=[r[:] for r in rows]; n=len(a)
    d=s=1
    for j in range(n-1):
        if not a[j][j]:
            t=next(i for i in range(j+1,n) if a[i][j])
            a[j],a[t]=a[t],a[j];s=-s
        for i,k in product(range(j+1,n),repeat=2):
            v=a[i][k]*a[j][j]-a[i][j]*a[j][k]
            assert v%d==0
            a[i][k]=v//d
        d=a[j][j]
    return s*a[-1][-1]
def ev(soft,sign,k):
    total=lambda i,j: sum(t[i]*p[j] for p,t in soft)
    L=[(1,0),(-k,1)]+[p for p,t in soft]
    T=[tuple(-total(i,0)-k*total(i,1) for i in range(2)),tuple(-total(i,1) for i in range(2))]+[t for p,t in soft]
    for i,j in product(range(2),repeat=2):
        assert sum(u[i]*v[j] for u,v in zip(L,T))==0
    pos=[i for i,t in enumerate(sign) if t];neg=[i for i,t in enumerate(sign) if not t]
    B=[[[x[0]*y[1]-x[1]*y[0] for y in q] for x in q] for q in (L,T)]
    row=[0]*D
    for g,h in product(permutations(pos),permutations(neg)):
        p=g+h
        for j,G in enumerate(graphs):
            v=1
            for typ,A in enumerate(G):
                for x,y in A:
                    v*=B[typ][p[x]][p[y]]
                    if not v:break
                if not v:break
            row[j]+=v
    return row
def newton(rows,e):
    poly=[1];out=[0]*D
    for j in range(w+1):
        if e<=j:
            for i,v in enumerate(rows[0]):
                assert v%factorial(j)==0
                out[i]+=poly[e]*(v//factorial(j))
        poly=[a-j*b for a,b in zip([0]+poly,poly+[0])]
        rows=[[v-u for u,v in zip(x,y)] for x,y in zip(rows,rows[1:])]
    return out
def planes(soft):
    u,v=soft[0]
    for j,(x,y) in enumerate(soft):
        if u[0]*x[1]!=u[1]*x[0] or v[0]*y[1]!=v[1]*y[0]:return j
    return len(soft)
tots={};legacy=cases=nr=0
for w,n,dims in json.load(open('chars.json')):
    if w==18 and n>5: continue
    for b,D in enumerate(dims[:n//2+1]):
        if not D:continue
        a=n-b;copies=1+(a!=b)
        d=json.load(open(f'm{w}_{n}_{b}.json'))
        assert d['key']==[w,n,b] and D==d['D']
        graphs=d['graphs'];assert len(graphs)==D
        for A,B in graphs:
            assert len(A)+len(B)==w
            for i in range(n):
                assert sum(i in e for e in A)-sum(i in e for e in B)==(4 if i<a else -4)
        for label in ['generic','growth']+(['legacy'] if w==14 else []):
            z=d[label];rows=z['rows'];tags=z['tags'];r=len(rows)
            assert len(tags)==r
            if label=='generic':assert r==D
            if r==D:assert determinant(rows)==int(z['det'])!=0
            if r:assert fmpz_mat(rows).rank()==r
            for row,t in zip(rows,tags):
                nr+=1
                if label=='generic':
                    assert row==ev(t,[1]*a+[0]*b,0)
                else:
                    soft,sign,deg=t
                    assert len(soft)==n-2 and set(sign)<={0,1} and sum(sign)==a and len(sign)==n
                    assert deg>=(5 if label=='legacy' else n-planes(soft))
                    e=deg-4*(sign[0]-sign[1])
                    assert 0<=e<=w
                    assert row==newton([ev(soft,sign,k) for k in range(w+1)],e)
            if label=='growth':
                expected=D
                if (w,n,b)==(16,7,0):expected=1
                if n==8:
                    expected=int(b%2==0)
                    for vec in d.get('null',[]):
                        assert all(not x or sum(len(set(map(tuple,g))) for g in G)==7 for x,G in zip(vec,graphs))
                assert r==expected
                if r<D:
                    Z=d['null'];assert fmpz_mat(Z).rank()==len(Z)==D-r
                    assert all(sum(x*y for x,y in zip(z,row))==0 for z in Z for row in rows)
                u,v=tots.get((w,n),(0,0));tots[w,n]=(u+r*copies,v+D*copies)
            if label=='legacy':legacy+=r*copies
        cases+=1
        print(w,n,b,'verified')
print('cases',cases,'rows',nr,'weight 14 previous threshold',legacy)
for k,v in tots.items():print(k,v)
assert legacy==31 and sum(x for (w,n),(x,y) in tots.items() if w<16)==72
assert sum(x for (w,n),(x,y) in tots.items() if w<=16 and n==5)==66 and tots[18,5]==(86,86)
assert sum(y-x for (w,n),(x,y) in tots.items() if w==16)==8
print('VERIFIED')
