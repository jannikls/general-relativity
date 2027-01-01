"""Use independent pair coordinates for algebraic curvature."""
if not __debug__: raise RuntimeError("Certification requires assertions.")
import rebuild as b
from itertools import product,combinations,combinations_with_replacement as cwr
from collections import defaultdict
def pairsquare(a,c):
    out=defaultdict(int)
    for i,j in [(*a,),a[::-1]]:
        for k,l in [c,c[::-1]]:
            val=(1 if i<j else -1)*(1 if k<l else -1)
            out[i,j,k,l]=val;out[k,l,i,j]=val
    return dict(out)
def basis():
    # Symmetric pair matrix less one alternation per quadruple.
    for a,c in cwr(combinations(b.V,2),2):
        if len(set(a+c))<4:yield pairsquare(a,c)
    for i,j,k,l in combinations(b.V,4):
        x=pairsquare((i,j),(k,l)); y=pairsquare((i,k),(j,l));z=pairsquare((i,l),(j,k))
        yield b.plus((1,x),(1,y)); yield b.plus((1,z),(1,y))
def riemann(w):
    for (i,j,k,l),x in w.items():
        b.require(x==w[k,l,i,j]==-w[j,i,k,l] and x+w.get((i,k,l,j),0)+w.get((i,l,j,k),0)==0)
def check():
    r=b.variations(b.rest,b.rest); D=b.D
    ct=0;we=[];general=[]
    for w in basis():
        riemann(w);ct+=1
        a=b.Curv(w)
        sch=b.plus((2*(D-1),a.r),(-a.s,b.metric))
        q=b.Curv(b.plus((2*(D-1)*(D-2),w),(1,b.kul(b.metric,sch))))
        b.require(not q.r);riemann(q.w)
        trace=[0]*len(r)
        for i,j in cwr(b.N,2):
            h=b.hessian(a,r[i],r[j]);f=b.hessian(q,r[i],r[j])
            if any(h):general.append(h)
            if any(f):we.append(f)
            u,v,e,t=b.combos(f);x,y,z,m=b.combos(h)
            b.require(u==v==e==z==0)
            if b.pairs[j][0]==b.pairs[j][1]:trace[i]+=m
            if i!=j and b.pairs[i][0]==b.pairs[i][1]:trace[j]+=m
        if D>4:b.require(not any(trace))
    b.require(ct==D*D*(D*D-1)//12)
    print(D,'pair basis',ct,'X6, Weyl T1/T2, D>4 Z trace OK. slot ranks full/Weyl',b.eliminate(general)[0],b.eliminate(we)[0])
    d=b.d;nt=nb=0
    for t in b.harmonic():
        M=b.gradient(r,b.rest,b.jets(t,D-1))
        def off(i,j):
            x,y=b.pairs[i];a,c=b.pairs[j]
            return t.get((x-1,y-1,a-1),0)*(1+(x!=y)) if c==D-1 else 0
        b.require(M==b.matrix(lambda i,j:24*(off(j,i)-off(i,j))))
        nt+=1
    for x,y in cwr(range(1,D-1),2):
        if x==y==D-2:continue
        X=b.sym(x,y)
        if x==y:X[D-2,D-2]=-1
        w=b.kul(X,{(0,0):1,(D-1,D-1):1,(0,D-1):-1,(D-1,0):-1})
        r0=[int(i==j<D-1) for i,j in b.pairs]
        v=[(1+(i!=j))*X.get((i,j),0) for i,j in b.pairs]
        M=b.gradient(r,b.rest,{0:b.plus((-1,w)),D-1:w})
        b.require(M==b.matrix(lambda i,j:12*(r0[j]*v[i]-v[j]*r0[i])))
        nb+=1
    b.require(nt==d*(d+1)*(d+2)//6-d and nb==d*(d+1)//2-1)
    print(D,'independent transverse',nt,'longitudinal',nb,'OK')
for D in range(4,8):b.init(D);check()
