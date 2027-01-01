"""Vary fully lowered curvature, then contract. Entries are arrays of linear differential operators."""
from field4 import *
from itertools import product,combinations_with_replacement
from functools import cache
from math import lcm,perm,prod
import flint as fl,sys
if not __debug__: raise SystemExit(2)
t,s=variables('t','s')
D=t-s
axes=range(3)
def system(E,m,N):
    a,b,c=E
    p,q=[prod(x-i for i in E) for x in [t,s]]
    g=[-q/D**3,p/D**3,4*p*q/D**4]
    inv=[1/x for x in g]
    w=prod((x-a)*(x-c) for x in (t,s))/D**4
    h=[v/D**N for v in g+[w]*3+[R(1)]*2]
    def label(i,j):return i if i==j else 2+i+j
    @cache
    def dg(i,j,*ds):
        if i!=j or 2 in ds:return R()
        v=g[i]
        for k in ds:v=v.diff(k)
        return v
    def dd(f,i,j,k,l):
        return (f(i,l,j,k)+f(j,k,i,l)-f(i,j,k,l)-f(k,l,i,j))/2
    @cache
    def C(a,i,j):return (dg(a,j,i)+dg(a,i,j)-dg(i,j,a))/2
    @cache
    def cur(i,j,k,l):
        return dd(dg,i,j,k,l)+sum(inv[r]*(C(r,i,l)*C(r,j,k)-C(r,i,j)*C(r,k,l)) for r in axes)
    # indices (i,j) free, (k,l) contracted
    def grad(a,b,i):
        if i==2:return R()
        return (1/(t-a)-1/(t-b) if i==0 else 1/(s-b)-1/(s-a))/2
    du=[[grad(*e,i) for i in axes] for e in [(b,c),(a,b)]]
    for i,j in combinations_with_replacement(axes,2):
        def G(r,d):return 2*du[r][d]+du[1-r][d]
        assert not sum(inv[k]*cur(i,j,k,k) for k in axes)-sum(du[r][i]*G(r,j) for r in range(2))
        op={}
        def add(f,v,*idx):
            if not v:return
            key=f,idx.count(0),idx.count(1)
            op[key]=op.get(key,R())+v*m**idx.count(2)
        def dc(r,u,v,z):
            add(label(r,u),z/2,v)
            add(label(r,v),z/2,u)
            add(label(u,v),-z/2,r)
        for k,l in product(axes,repeat=2):
            add(label(k,l),-inv[k]*inv[l]*cur(i,j,k,l))
            add(label(k,l),-inv[k]*inv[l]*sum(inv[r]*(C(k,i,r)*C(l,j,r)-C(k,i,j)*C(l,r,r)) for r in axes))
            f=inv[k]*inv[l]
            dc(l,i,k,f*C(l,j,k))
            dc(l,j,k,f*C(l,i,k))
            dc(l,i,j,-f*C(l,k,k))
            dc(l,k,k,-f*C(l,i,j))
        for k in axes:
            z=inv[k]/2
            add(label(i,k),z,j,k)
            add(label(j,k),z,i,k)
            add(label(i,j),-z,k,k)
            add(k,-z,i,j)
        for r in range(2):
            add(6+r,-G(r,i),j)
            add(6+r,-G(r,j),i)
        # use Euler operators for t,s, acting on any monomial
        from math import comb
        shifts={}
        for (f,d,e),z in op.items():
            for r,u in product(range(d+1),range(e+1)):
                v=h[f]
                for dim in [0]*(d-r)+[1]*(e-u):v=v.diff(dim)
                key=f,r,u
                shifts[key]=shifts.get(key,R())+z*v*comb(d,r)*comb(e,u)
        common=D.a**0
        for z in shifts.values():common*=z.b/common.gcd(z.b)
        polys={key:(common/z.b)*z.a for key,z in shifts.items() if z}
        L=lcm(*(int(y.q) for z in polys.values() for y in z.coeffs()))
        yield {key:(z*L) for key,z in polys.items()}
def ansatz(n):
    for f in range(8):
        if f in (1,5):continue
        for i,j in product(range(n+2),repeat=2):
            if i+j>3*n//2+(f==4):continue
            if f in (0,4):
                if i<=n and j<(n if f==0 else n+2):yield [(f,i,j,1),(f+1,j,i,-1)]
            elif f in (2,3):
                if i<j<=n:yield [(f,i,j,1),(f,j,i,-1)]
            elif i<=j<n:yield [(f,i,j,1)]+([(f,j,i,1)] if i!=j else [])
def check(E,l,m):
    N=2*l; cols=list(ansatz(N)); n=len(cols)
    rows=[];proj={}
    for op in system(E,m,N):
        tab={}
        for col,terms in enumerate(cols):
            y=0
            for f,i,j,sign in terms:
                for (k,r,u),w in op.items():
                    if f==k and i>=r and j>=u:
                        y+=w*(perm(i,r)*perm(j,u)*sign)*t.a**(i-r)*s.a**(j-u)
            if y:
                for ij,z in y.terms():
                    if ij not in tab:tab[ij]=[0]*n
                    tab[ij][col]=int(z)
        rows+=list(tab.values())
    for end,rod in [(E[0],0),(E[2],1)]:
        tab=[[0]*n for _ in range(N+1)]
        for col,terms in enumerate(cols):
            for f,i,j,sign in terms:
                if f in (6,7) and i+j==3*l:proj.setdefault((f,i,j),[0]*n)[col]=sign
                if f in (6,7,rod):
                    r,k=(i,j) if rod==0 else (j,i)
                    tab[k][col]+=sign*end**r*({rod:1,6:-2-2*rod,7:-4+2*rod}[f])
        rows+=tab
    A=fl.fmpz_mat(rows)
    # choose a full row basis mod a fresh prime, then use an exact solve over Q
    T,r=fl.nmod_mat(A.transpose(),1000000007).rref()
    pick=[]; k=0
    for i in range(r):
        while not T[i,k]:k+=1
        pick.append(rows[k]);k+=1
    U,rr=fl.fmpq_mat(pick).rref()
    assert rr==r
    J=[];k=0
    for i in range(r):
        while not U[i,k]:k+=1
        J.append(k);k+=1
    V=fl.fmpz_mat(n,n-r)
    for j,k in enumerate(sorted(set(range(n))-set(J))):
        scale=lcm(*(int(U[i,k].q) for i in range(r)))
        V[k,j]=scale
        for i,u in enumerate(J):V[u,j]=int(-scale*U[i,k])
    assert (A*V).is_zero()
    lead=(fl.fmpz_mat(list(proj.values()))*V).rank()
    print(E,l,m,'rows',len(rows),'cols',n,'rank',r,'kernel',n-r,'leading',lead,flush=True)
    assert lead==2 and n-r==[[],[],[17],[42],[77,73],[123,119],[179,175,171]][l][m//2-1]
if __name__=='__main__':
    for E in [(1,0,-1),(3,1,0)]:
        for l in range(2,7):
            for m in range(2,l+1,2):check(E,l,m)
