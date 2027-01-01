"""Independent high-order Jacobi rank bounds over Q in D=5,6."""
from exact import *
import random
rng=random.Random(391)
def vec():return tuple(rng.randint(-5,5) for _ in range(4))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def comb(a,x,b,y):return tuple(a*i+b*j for i,j in zip(x,y))
def line(a,b):
    w=wedge(a,b)
    return tuple(w.get(i,0) for i in [(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)])
def plane():
    p=vec();q=vec() if D==6 else (-p[3],-p[2],p[1],p[0])
    a=vec()
    P=[line(p,comb(dot(q,a),vec2,-dot(q,vec2),a)) for vec2 in [vec(),vec()]]
    for x,y in product(P,repeat=2):
        assert dot(x[:3],y[3:])+dot(x[3:],y[:3])==0
        if D==5: assert x[2]+x[5]==0
    return [x[:D] for x in P]
def jac(p):return [wedge(p,unit(D,i)) for i in range(D)]
def res(a,b):
    return [a.get(i,0)*b.get(j,0)+a.get(j,0)*b.get(i,0) for i,j in combinations_with_replacement(ix,2)]
def J(A):
    p,q=A
    for u in [p,q,comb(1,p,1,q)]:
        for a,b in combinations_with_replacement(jac(u),2):
            yield res(a,b)
def independent(rows):
    piv={}
    for v in rows:
        x=v[:]
        for j,s in piv.items():
            if x[j]:
                x=comb(s[j],x,-x[j],s)
                g=gcd(*x)
                if g:x=tuple(t//g for t in x)
        if any(x):
            j=next(i for i,t in enumerate(x) if t)
            piv[j]=x
            yield v,j
for D in (6,5):
    rows=[];ps=[]
    ix=list(combinations(range(D),2))
    target=D*D*(D*D-1)//12
    while len(ps)<6:
        P=plane()
        if not wedge(*P):continue
        ps.append(P)
        rows+=list(J(P))
        basis=list(independent(rows))
        print('D',D,'plane',len(ps),P,'rank',len(basis))
        if len(ps)==3:
            assert rank(sum(ps,[]))==D
            print('first three span the vector representation')
        if len(basis)==target: break
    assert len(basis)==target and len(ps)<=D-1
    cols=[j for _,j in basis]
    # Bareiss verification on the original integer rows and the pivot columns.
    minor=det([[v[j] for j in cols] for v,_ in basis])
    assert minor
    print('nonzero minor, digits',len(str(abs(minor))),'sign',1 if minor>0 else -1)
print('PASS Jacobi spans')
