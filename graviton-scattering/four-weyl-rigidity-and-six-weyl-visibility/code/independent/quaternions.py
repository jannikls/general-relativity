"""Independent model: monomials f(x) e_i D^a, e_i e_j = sign(i,j) e_(i xor j).
SymPy rational function field, no python-flint quaternion or primary imports.
Replay the specified draws, but do a separate elementary reduction for both families.
"""
from sympy.polys.fields import field
from sympy import QQ
from math import comb
from random import Random
from functools import lru_cache
K,x=field('x',QQ)
def must(v):
    if not v: raise ArithmeticError
def scalar(c=1,p=0,i=0): return {(p,i):K(c)} if c else {}
def summ(*ops):
    o={}
    for op in ops:
        for index,c in op.items():
            o[index]=o.get(index,K.zero)+c
    return {k:v for k,v in o.items() if v}
def neg(a): return {k:-v for k,v in a.items()}
def degree(a): return max((k for k,i in a),default=-999)
signs=[[1,1,1,1],[1,-1,1,-1],[1,-1,-1,1],[1,1,-1,-1]]
@lru_cache(12000)
def dx(c): return c.diff(x)
def mul(a,b):
    o={}
    for (q,j),y in b.items():
        for d in range(1+degree(a)):
            if not y: break
            for (p,i),z in a.items():
                if p>=d:
                    key=p+q-d,i^j
                    o[key]=o.get(key,K.zero)+z*y*(signs[i][j]*comb(p,d))
            y=dx(y)
    return summ(o)
def adj(a):
    return summ(*(mul(scalar((-1)**p,p),scalar(-z if i else z,0,i)) for (p,i),z in a.items()))
def coeff(a,d): return {(0,i):z for (p,i),z in a.items() if p==d}
def inverse(a):
    r=adj(a)
    k=mul(a,r); must(set(k)=={(0,0)})
    return {i:c/k[0,0] for i,c in r.items()}
indices=range(4)
def symmetry(M,skew=False):
    for i in indices:
        for j in indices:
            v=adj(M[j,i])
            must(M[i,j]==(neg(v) if skew else v))
def basis_transform(M,i,j,B):
    # Evaluate (1 + E_ij B)^dag M (1 + E_ij B) without in-place order dependence.
    N=M.copy()
    for r in indices:
        N[r,j]=summ(N[r,j],mul(M[r,i],B))
        N[j,r]=summ(N[j,r],mul(adj(B),M[i,r]))
    N[j,j]=summ(N[j,j],mul(adj(B),mul(M[i,i],B)))
    return N
def orders(H): return [degree(H[i,i]) for i in indices]
def reduce(H,J):
    for step in range(200):
        ds=orders(H)
        if min(ds)<0: return ds,step,False
        seq=sorted(indices,key=ds.__getitem__)
        for k,j in enumerate(seq):
            opts=[i for i in seq[:k] if degree(H[i,j])>=ds[i]]
            if opts: break
        else:
            symmetry(H); symmetry(J,True)
            bound=all(degree(J[i,j])<=(ds[i]+ds[j])//2-1 for i,j in J)
            return ds,step,bound and sorted(ds)==[0,0,2,2]
        # Full right division, choosing the first eligible pivot of the reduced prefix.
        i=opts[0]
        u,v=H[i,i],H[i,j]
        inv=inverse(coeff(u,ds[i]))
        Q={}
        while degree(v)>=ds[i]:
            d=degree(v)
            t=neg(mul(mul(inv,coeff(v,d)),scalar(1,d-ds[i])))
            Q=summ(Q,t)
            v=summ(v,mul(u,t))
            must(degree(v)<d)
        H,J=(basis_transform(M,i,j,Q) for M in (H,J))
        must(H[i,j]==v)
    raise RuntimeError('descent')
def test(r,kind,tag):
    orig=kind=='source'
    def rn(): return r.randrange(-2,3)
    def quat(p,*cs): return summ(*(scalar(v,p,i) for i,v in enumerate(cs)))
    def lin(): return quat(0,rn()+(rn() if orig else 1)*x,rn(),rn(),rn())
    def pos(): return scalar(r.randrange(1,4)+r.randrange(2)*x*x)
    H={(i,j):{} for i in indices for j in indices}
    J=H.copy()
    D=scalar(1,1)
    for i in range(2):
        j=i+2
        if orig:
            H[i,i]=pos()
            kinetic=mul(mul(D,pos()),D)
            H[j,j]=summ(pos(),neg(kinetic))
        elif kind=='extra':
            H[i,i]=scalar(i+1)
            H[j,j]=summ(scalar(),scalar(-1,2))
        else:
            H[i,i]=scalar((-1)**i)
            H[j,j]=summ(scalar((-1)**(1+i),2),scalar(-1,6))
        J[i,j],J[j,i]=scalar(-1),scalar()
    if orig:
        H[2,3]=lin(); H[3,2]=adj(H[2,3])
    if kind=='control': H[2,3]=H[3,2]=scalar(-1,6)
    else: J[2,3]=J[3,2]=D
    for s in range({'source':3,'extra':4,'control':0}[kind]):
        i,j=r.sample(indices,2)
        u=lin()
        if orig: v=r.choice([quat(1,0,1),quat(1,1,0,1),quat(1,x,0,0,1)])
        else: v=summ(quat(1,1,rn(),rn(),rn()),quat(2,0,1,1) if s==0 else {})
        B=summ(u,v)
        if orig: B=neg(B)
        H,J=(basis_transform(M,i,j,B) for M in (H,J))
    symmetry(H); symmetry(J,True)
    h=max(map(degree,H.values())); j=max(map(degree,J.values()))
    ds,k,passage=reduce(H,J)
    print(kind,tag,'H J',h,j,'reduction',k,'orders',ds,'accepted',passage)
    must(passage==(kind!='control'))
    return h,j
D=scalar(1,1); X=scalar(x)
must(summ(mul(D,X),neg(mul(X,D)))==scalar())
must(mul(scalar(i=1),scalar(i=2))==neg(mul(scalar(i=2),scalar(i=1)))==scalar(i=3))
import re
from pathlib import Path
actual=[]
for seed in (1,2):
    r=Random(seed)
    actual.extend(test(r,'source',(seed,k)) for k in range(5))
extra=[test(Random(s),'extra',s)[0] for s in range(1094,1106)]
test(None,'control','indefinite')
exp=re.findall(r'disguised orders H (\d+), J (\d+)',Path('evidence/source_q.log').read_text())
must(actual==[(int(h),int(j)) for h,j in exp])
must(extra==[int(k) for k in re.findall(r'ord H (\d+)',Path('evidence/ore.log').read_text())])
print('PASS 10 source and 12 extra inputs, indefinite rejected')
