"""Audit witnesses without importing the generating engine or FLINT."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from itertools import permutations, product, combinations
from functools import lru_cache
from fractions import Fraction as Q
from math import prod
from collections import defaultdict
import json,glob
def determinant(M):
    A=[list(map(Q,row)) for row in M]; n=len(A); ans=Q(1)
    for i in range(n):
        if not A[i][i]:
            j=next((j for j in range(i+1,n) if A[j][i]),None)
            if j is None: return 0
            A[i],A[j]=A[j],A[i]; ans=-ans
        ans*=A[i][i]
        for j in range(i+1,n):
            c=A[j][i]/A[i][i]
            A[j]=[x-c*y for x,y in zip(A[j],A[i])]
    assert ans.denominator==1
    return int(ans)
def kin(S,x):
    v=[-sum(l[1]*t[i] for l,t in S) for i in range(2)]
    u=[-sum(l[0]*t[i] for l,t in S)-x*v[i] for i in range(2)]
    L=[[[1,0],u],[[x,1],v]]+S
    P=[[a*b for a in l for b in t] for l,t in L]
    assert [sum(z) for z in zip(*P)]==[0]*4
    return L,P
def brackets(V):
    return [[a*d-b*c for c,d in V] for a,b in V]
def raw(G,a,L):
    B,C=(brackets([p[i] for p in L]) for i in (0,1))
    out=[0]*len(G)
    for s in permutations(range(a)):
        for t in permutations(range(a,len(L))):
            p=s+t
            for j,g in enumerate(G):
                out[j]+=prod((C if f else B)[p[i]][p[k]] for f,i,k in g)
    return out
@lru_cache(None)
def weights(m,i):
    nodes=range(-m,1)
    out=[]
    for a in nodes:
        P=[Q(1)]
        for b in nodes:
            if b!=a:
                P=[(x-b*y)/(a-b) for x,y in zip([Q(0)]+P,P+[Q(0)])]
        out.append(P[i])
    return out
def coefficient(m,i,ev):
    return [sum(c*v for c,v in zip(weights(m,i),col)) for col in zip(*(ev(x) for x in range(-m,1)))]
def blind(S,h,x):
    L,P=kin(S,x)
    F=prod(determinant(M) for M in combinations(P,4))
    # permutation sums, with stabilizer sizes 48 and 72 for six equal helicities
    def sums(T):
        n=len(T); B=brackets(T)
        pairs=triples=0
        for p in permutations(range(n)):
            if n%2==0: pairs+=prod(B[i][j]**4 for i,j in zip(p[::2],p[1::2]))
            if n%3==0: triples+=prod((B[i][j]*B[j][k]*B[k][i])**2 for i,j,k in zip(p[::3],p[1::3],p[2::3]))
        return pairs//{2:2,4:8,6:48}.get(n,1),triples//{3:6,6:72}.get(n,1)
    X,Y=([p[j] for p,s in zip(L,h) if s==1-2*j] for j in (0,1))
    c,d=sums(X); e,f=sums(Y)
    return [F*t for t in (c*(not Y),d*(not Y),c*e*(len(Y)==2),d*f*(len(Y)==3),c*e*(len(Y)==4),e*(not X),f*(not X))]
minors=[]
def certify(name,M):
    if not M: return
    assert len(M)==len(M[0])
    d=determinant(M)
    assert d,name
    minors.append((name,d,M))
def restrict(name,I,A):
    certify(name,[[row[i] for i in I] for row in A])
totals=defaultdict(lambda:[0]*3)
nb=ng=nc=nf=0
for path in sorted(glob.glob('evidence/block_*.json')):
    z=json.load(open(path)); n=z['n']; b=z['b']; w=z['w']; r=z['r']; a=n-b
    name=f'{w}_{n}_{b}'; G=z['G']; nb+=1
    P,I,A=z['independent']
    assert len(G)==len(I)==len(A)==r
    for g in G:
        assert len(g)==w
        assert [sum((1-2*t)*((i==m)+(j==m)) for t,i,j in g) for m in range(n)]==[4]*a+[-4]*b
    for i in I:
        S,x=P[i]
        assert raw(G,a,kin(S,x)[0])==[row[i] for row in A]
        ng+=1
    restrict(name+'_basis',I,A)
    for tag,((labels,J,E),null,cnt) in z['cuts'].items():
        D=int(tag[4:])
        assert len(E)+len(null)==r
        free=[j for j in range(r) if j not in J]
        if free: assert determinant([[v[j] for j in free] for v in null])
        assert len(labels)==len(J)==len(E)
        for (S,h,d),row in zip(labels,E):
            if tag.startswith('stat'): assert all(l==t for l,t in S)
            assert d>=D and h.count(1)==a
            def evalat(x):
                L=kin(S,x)[0]
                return raw(G,a,[p for s in (1,-1) for p,u in zip(L,h) if u==s])
            off=2*h[0]-2*h[1]
            assert coefficient(w-2*n+4-off,d-off,evalat)==row
            assert all(sum(x*y for x,y in zip(row,v))==0 for v in null)
            nc+=1
        restrict(name+'_'+tag,J,E)
    t=totals[w,n]
    for j,d in enumerate([None,n,(w-2)//4+2]):
        t[j]+=(1+(2*b!=n))*(r if d is None else len(z['cuts']['stat'+str(d)][0][1]))
    if w==14 and z['cuts']['stat5'][1]:
        print('kernel',name,z['cuts']['stat5'][1])
assert nb==39,nb
print('w n   dim base cut')
for k,t in sorted(totals.items()): print(*k,' ',*t)
for cut,target in ((lambda w,n:w<=14,[72,40,60]),(lambda w,n:n==5,[66,58,64])):
    v=[sum(t[i] for k,t in totals.items() if cut(*k)) for i in range(3)]
    print('aggregate',v)
    assert v==target
F=json.load(open('evidence/volumes.json'))
for kind,case in F.items():
    memo=set()
    for D,(labels,I,A) in case['ranks'].items():
        assert len(labels)==len(I)==len(A)
        for (S,h,d),row in zip(labels,A):
            assert d>=int(D)
            if kind=='cross': assert all(u==v for u,v in S[:3]) and S[3][0]!=S[3][1]
            key=str((S,h,d,row))
            if key in memo: continue
            memo.add(key)
            off=2*(h[0]-h[1])
            assert coefficient(18-off,d-off,lambda x:blind(S,h,x))==row
            nf+=1
        restrict('F_'+kind+'_'+D,I,A)
S,h,V,f,_=F['cross']['example']
for i,M in enumerate(combinations(kin(S,1)[1],4)):
    assert determinant(M)==V[i]
    certify('vol_'+str(i),M)
assert prod(V)==f
assert (ng,nc,nf,len(minors))==(64,127,30,118)
assert len({k for k,d,M in minors})==118
with open('evidence/minors.txt','w') as out:
    for name,d,M in minors:
        print(name,len(M),d,file=out)
        for row in M: print(*row,file=out)
print('blocks',nb,'generic columns',ng,'contact rows',nc,'distinct F rows within families',nf,'signed determinants',len(minors))
