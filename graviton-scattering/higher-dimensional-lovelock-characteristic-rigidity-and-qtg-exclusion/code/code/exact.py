"""Integer tensor contractions and polynomial interpolation. Only CPython stdlib."""
if not __debug__:
    raise RuntimeError("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from itertools import product, permutations, combinations, combinations_with_replacement
from collections import defaultdict
from fractions import Fraction as Q
from math import prod, factorial, gcd
import json

def det(m):
    a=[r[:] for r in m]
    sign=last=1
    for k in range(len(a)-1):
        p=next((i for i in range(k,len(a)) if a[i][k]),None)
        if p is None: return 0
        if p!=k:
            sign=-sign
            a[k],a[p]=a[p],a[k]
        x=a[k][k]
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                a[i][j],r=divmod(a[i][j]*x-a[i][k]*a[k][j],last)
                assert r==0
        last=x
    return sign*a[-1][-1]

def mat(n,f): return [[f(i,j) for j in range(n)] for i in range(n)]
def add(A,B,c=1): return mat(len(A),lambda i,j:A[i][j]+c*B[i][j])
def zero(A): return all(not any(r) for r in A)
def transpose(A): return list(map(list,zip(*A)))
def exactdiv(A,c):
    assert all(x%c==0 for r in A for x in r)
    return [[x//c for x in r] for r in A]
def pencil(A,B):
    # Newton forward differences through degree n, two extra evaluations.
    n=len(A)
    v=[det(add(A,B,x)) for x in range(n+1)]
    a0=v[0]
    assert a0
    coeff=[0]*(n+1)
    basis=[1]
    for k in range(n+1):
        t,r=divmod(v[0],factorial(k))
        assert not r
        for j,y in enumerate(basis): coeff[j]+=t*y
        basis=[p-k*q for p,q in zip([0]+basis,basis+[0])]
        v=[b-a for a,b in zip(v,v[1:])]
    for x in (-2,n+2):
        assert sum(c*x**i for i,c in enumerate(coeff))==det(add(A,B,x))
    while not coeff[-1]: coeff.pop()
    return [Q(c,a0) for c in coeff]

def rank(rows):
    piv={}
    for row in rows:
        v=list(map(Q,row))
        for i,u in piv.items():
            if v[i]: v=[x-v[i]*y for x,y in zip(v,u)]
        if any(v):
            i=next(i for i,x in enumerate(v) if x)
            piv[i]=[x/v[i] for x in v]
    return len(piv)

def acc(*terms):
    out=defaultdict(int)
    for c,u in terms:
        for i,x in u.items(): out[i]+=c*x
    return {i:x for i,x in out.items() if x}
def wedge(p,q):
    return {(i,j):x*b-y*a for i,(x,a) in enumerate(zip(p,q))
            for j,(y,b) in enumerate(zip(p,q)) if x*b!=y*a}
def outer(u,v): return {i+j:x*y for i,x in u.items() for j,y in v.items()}
def unit(d,i): return tuple(int(k==i) for k in range(d))
def sym(i,j): return {(i,j):1,(j,i):1}
def sg(i): return -1 if i==0 else 1
def cv(W):
    R=defaultdict(int)
    for (a,b,c,d),x in W.items():
        if a==c: R[b,d]+=sg(a)*x
    s=sum(sg(a)*x for (a,b),x in R.items() if a==b)
    return {4:W,2:acc((1,R)),0:{():s} if s else {}}
def weyl(W):
    assert not cv(W)[2]
    for (i,j,k,l),x in W.items():
        assert x==-W[j,i,k,l]==W[k,l,i,j]
        assert x+W.get((i,k,l,j),0)+W.get((i,l,j,k),0)==0
def jet(G):
    for W in G: weyl(W)
    for a,W in enumerate(G):
        for (i,j,k,l),x in W.items():
            assert x+G[i].get((j,a,k,l),0)+G[j].get((a,i,k,l),0)==0

# Curvature slots in the order I1, I2, RicRicRiem, R Riem^2, Ric Riem^2,
# tr Ric^3, R Ric^2, R^3. Each label occurs twice.
forms=[('abcd','cdef','efab'),('abcd','aecf','bedf'),('ab','cd','acbd'),
       ('','abcd','abcd'),('ab','aijk','bijk'),('ab','bc','ca'),('','ab','ab'),('','','')]
T1=[2,0,0,3,-12,0,0,0]         # 2 T1
T2=[0,8,-24,3,0,0,0,0]         # 8 T2
X6=[4,-8,24,3,-24,16,-12,1]
def Z(D):
    return [0,8*(2*D-3)*(D-4),24*D,3*(3*D-8),-24*(D-2),48*(D-2),-12*(3*D-4),3*D]

def split(batch,slot,shared,free,up):
    table=defaultdict(list)
    for i,W in enumerate(batch):
        for key,x in W[len(slot)].items():
            idx=dict(zip(slot,key))
            table[tuple(idx[c] for c in shared)].append(
                (i,tuple(idx[c] for c in free),x*prod(sg(idx[c]) for c in up)))
    return table

def bilinear(W,L,R,forms=forms):
    # Join the two small sparse perturbations on shared labels. Look up
    # the remaining labels in the background. Include all six slot assignments.
    bg=cv(W)
    B=[]
    for f in forms:
        a=[[0]*len(R) for _ in L]
        for x,y,z in permutations(f):
            u=bg[len(z)]
            if not u: continue
            common=[c for c in x if c in y]
            i1=[c for c in z if c in x]
            i2=[c for c in z if c in y]
            reorder=[z.index(c) for c in i1+i2]
            b={tuple(k[i] for i in reorder):v for k,v in u.items()}
            left=split(L,x,common,i1,x)
            right=split(R,y,common,i2,i2)
            for key,entries in left.items():
                pair=right.get(key,())
                for i,I,v in entries:
                    for j,J,w in pair:
                        a[i][j]+=v*w*b.get(I+J,0)
        B.append(a)
    return B

def linear(B,c):
    assert len(B)==len(c)
    return mat(len(B[0]),lambda i,j:sum(x*M[i][j] for x,M in zip(c,B)))

def harmonic(d):
    # Basis of harmonic cubics. Implement every trace constraint
    # by choosing each pure cube as the dependent coefficient instead.
    for a,b,c in combinations_with_replacement(range(d),3):
        if a==c: continue
        t={p:1 for p in permutations((a,b,c))}
        if a==b: t[c,c,c]=-1
        if b==c: t[a,a,a]=-1
        yield t
def profile(d,r):
    return acc(*[(((i+2)**2*(r+3)+7*(i+3)+r*r)%17-8,t)
                 for i,t in enumerate(harmonic(d))])

def frame(D,z,s=1):
    ell=(-1,)+tuple(s*int(i==z) for i in range(1,D))
    E=[unit(D,i) for i in range(1,D) if i!=z]
    w=[wedge(ell,e) for e in E]
    return ell,E,[[outer(a,b) for b in w] for a in w]
def wave(D,z,m,s=1):
    _,_,N=frame(D,z,s)
    W=acc(*[(-x,N[i][j]) for (i,j),x in m.items()])
    weyl(W)
    return W
def gradient(D,z,t,s=1):
    _,E,N=frame(D,z,s)
    G=[acc(*[(-x*E[k][a],N[i][j]) for (i,j,k),x in t.items() if E[k][a]]) for a in range(D)]
    jet(G)
    return G
def sumjet(*G): return [acc(*[(1,w) for w in t]) for t in zip(*G)]
def gram(d,t):
    return mat(d,lambda i,j:sum(t.get((i,k,l),0)*t.get((j,k,l),0) for k,l in product(range(d),repeat=2)))

class Slice:
    def __init__(self,D,p):
        self.D,self.p=D,p
        self.pairs=list(combinations_with_replacement(range(1,D),2))
        n=self.n=len(self.pairs)
        w=[wedge(p,unit(D,i)) for i in range(D)]
        # 2 dR = -sum h_ij (p ^ e_i) tensor (p ^ e_j)
        self.R=[cv(acc(*[(-1,outer(w[a],w[b])) for a,b in sym(i,j)])) for i,j in self.pairs]
        self.L=[]
        for c in range(D):
            u=[wedge(unit(D,c),unit(D,i)) for i in range(D)]
            self.L.append([cv(acc(*[(-1,outer(x[a],y[b])) for a,b in sym(i,j)
                           for x,y in [(u,w),(w,u)]])) for i,j in self.pairs])
        self.G=[]
        for r in self.R:
            scalar=r[0].get((),0)
            assert scalar%2==0
            self.G.append(acc((1,r[2]),(-scalar//2,{(i,i):sg(i) for i in range(D)})))
        self.A=mat(n,lambda i,j:-sum(self.G[j].get(k,0) for k in sym(*self.pairs[i])))
        assert self.A==transpose(self.A) and det(self.A)
    def h(self,W):
        B=bilinear(W,self.R,self.R)
        assert all(m==transpose(m) for m in B)
        return B
    def v(self,G):
        B=[mat(self.n,lambda i,j:0) for _ in forms]
        for c,W in enumerate(G):
            if W: B=[add(x,y) for x,y in zip(B,bilinear(W,self.L[c],self.R))]
        assert zero(linear(B,X6))
        V=exactdiv(linear(B,T1),4)
        assert V==exactdiv(linear(B,T2),8)
        assert zero(add(V,transpose(V)))
        return V
    def contracted(self,U):
        l=[sum(U.get(k,0)*x for k,x in g.items()) for g in self.G]
        return mat(self.n,lambda i,j:l[i]*l[j])
def predicted(S,t):
    z=S.D-1
    def cross(a,b):
        i,j=a
        k,l=b
        return (1+(i!=j))*t.get((i-1,j-1,k-1),0) if l==z and k<z and j<z else 0
    return [[-24*(cross(a,b)-cross(b,a)) for b in S.pairs] for a in S.pairs]

def exotic(S,W):
    D=S.D
    assert D==5
    def eps(p): return (-1)**sum(i>j for i,j in combinations(p,2))
    def C(*ix): return W.get(ix,0)
    v=[sum(eps((a,b,c,d,e))*sg(f)*sg(g)*C(b,c,f,g)*C(d,e,f,g)
           for b,c,d,e in permutations(i for i in range(D) if i!=a)
           for f,g in product(range(D),repeat=2)) for a in range(D)]
    v=[x//gcd(*v) for x in v]
    U={(a,b):sg(a)*sg(b)*sum(sg(i)*sg(j)*sg(k)*C(a,i,j,k)*C(b,i,j,k)
        for i,j,k in product(range(D),repeat=3)) for a,b in product(range(D),repeat=2)}
    B=S.contracted({(i,j):x*y for i,x in enumerate(v) for j,y in enumerate(v)})
    return v,B,S.contracted(U)

def read_pencils():
    # Validate the handoff before emitting any Lean or C++ input.
    def unique(items):
        obj = dict(items)
        if len(obj) != len(items):
            raise ValueError("duplicate key")
        return obj
    with open('pencils.json') as f:
        data = json.load(f, object_pairs_hook=unique)
    expected = {}
    for d in range(4,8):
        for tag in ('one_rest','one_tilt','rank_two'):
            expected[f'{d}_{tag}'] = 1
        if d >= 5:
            for tag in ('two_rest','two_tilt'):
                expected[f'{d}_{tag}'] = 1
            for tag in ('GR','EGB','EH_X6','EGB_X6','Z_one','Z_two','Z_many'):
                expected[f'{d}_{tag}'] = 2
        if d == 5:
            for tag in ('Z_equal_rest','Z_equal_tilt','vvG_rest','vvG_tilt','U_G_rest','U_G_tilt'):
                expected[f'{d}_{tag}'] = 2
    if data.keys() != expected.keys():
        raise ValueError("unexpected pencil inventory")
    for name,p in data.items():
        d = int(name[0])
        n = d*(d-1)//2
        if (p.keys() != {'A','B','step','ratio'} or type(p['step']) is not int
                or p['step'] != expected[name]):
            raise ValueError(name)
        for M in (p['A'],p['B']):
            if len(M) != n or any(len(r) != n or any(type(x) is not int for x in r) for r in M):
                raise ValueError(name)
        if list(map(str,pencil(p['A'],p['B']))) != p['ratio']:
            raise ValueError("bad determinant ratio " + name)
    return data
