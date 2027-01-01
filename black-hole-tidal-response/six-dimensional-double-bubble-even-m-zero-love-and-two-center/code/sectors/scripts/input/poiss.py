# Poisson problems on R^3 in bipolar monomials rLeft^a r2^b ; centre 1 at z=+d/2, centre 2 at z=-d/2 ; d=1
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as sp, itertools
d=sp.Integer(1); a_=sp.symbols
def add(D,k,v):
    if v!=0:
        D[k]=D.get(k,0)+v
        if D[k]==0: del D[k]
def mul(P,Q):
    o={}
    for (a,b),v in P.items():
        for (c,e),w in Q.items(): add(o,(a+c,b+e),v*w)
    return o
def lin(*t):
    o={}
    for c,P in t:
        for k,v in P.items(): add(o,k,c*v)
    return o
def lap(P):
    o={}
    for (a,b),v in P.items():
        add(o,(a-2,b),v*a*(a+1)); add(o,(a,b-2),v*b*(b+1))
        for k,w in (((a,b-2),1),((a-2,b),1),((a-2,b-2),-1)): add(o,k,v*a*b*w)
    return o
def gg(P,Q): # grad P . grad Q
    o={}
    for (a,b),v in P.items():
        for (c,e),w in Q.items():
            x=v*w; add(o,(a+c-2,b+e),x*a*c); add(o,(a+c,b+e-2),x*b*e)
            m=sp.Rational(a*e+b*c,2)*x
            for k,s in (((a+c,b+e-2),1),((a+c-2,b+e),1),((a+c-2,b+e-2),-1)): add(o,k,m*s)
    return o
h=sp.Rational(1,2)
z={(0,2):h,(2,0):-h}                         # z from the midpoint, d=1
rho2=lin((h,{(2,0):1,(0,2):1}),(-1,mul(z,z)),(-sp.Rational(1,4),{(0,0):1}))
A2=lin((1,mul(z,z)),(-h,rho2)); u={(-1,0):1}; v={(0,-1):1}; one={(0,0):1}
def solve(S,amin=-3,amax=5,bmin=-3,bmax=5,tot=(-6,6),par=None):
    ks=[(a,b) for a in range(amin,amax+1) for b in range(bmin,bmax+1) if tot[0]<=a+b<=tot[1] and (par is None or (a+b-par)%2==0)]
    rows={}
    for j,k in enumerate(ks):
        for kk,vv in lap({k:sp.Integer(1)}).items(): rows.setdefault(kk,{})[j]=vv
    for kk in S: rows.setdefault(kk,{})
    M=sp.zeros(len(rows),len(ks)+1)
    for i,(kk,r) in enumerate(rows.items()):
        for j,vv in r.items(): M[i,j]=vv
        M[i,len(ks)]=S.get(kk,0)
    from sympy.polys.matrices import DomainMatrix
    R,piv=DomainMatrix.from_Matrix(M).to_field().rref()
    if len(ks) in piv: return None
    R=R.to_Matrix(); G={}
    for i,j in enumerate(piv): add(G,ks[j],R[i,len(ks)])
    assert lin((1,lap(G)),(-1,S))=={}
    return G
src={}
for nm,X in (('A',A2),('z',z),('1',one),('u',u),('v',v)):
    src[nm,'uu']=mul(gg(u,u),X); src[nm,'vv']=mul(gg(v,v),X); src[nm,'uv']=mul(gg(u,v),X)
    src[nm,'w']=lin((1,mul(u,gg(v,X))),(-1,mul(v,gg(u,X))))
if __name__=='__main__':
    for k,S in src.items():
        p=(sum(next(iter(S)))%2) if S else 0
        G=solve(S,par=p); print(k,'source',{q:str(x) for q,x in S.items()} if len(S)<6 else '..','->',{q:str(x) for q,x in G.items()} if G is not None else 'NO Laurent solution',flush=True)
