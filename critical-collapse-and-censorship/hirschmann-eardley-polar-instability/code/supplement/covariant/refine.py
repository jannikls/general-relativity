from blind_scan import *
from scipy.linalg import lu_factor,lu_solve
import sys
def fixedbg(n,c):
    data=grid(n,c,True)
    p=[arb(l.strip()) for l in open(f'bg{n}_{c}.dat')]
    J,R=bg_matrix(data,p,True)
    fac=lu_factor(np.array(J.tolist(),float))
    for k in range(12):
        d=lu_solve(fac,np.array(R.entries(),float))
        p=[(v-float(dv)).mid() for v,dv in zip(p,d)]
        R=bg_matrix(data,p,True,False)[1]
        if max(abs(d))<1e-51:break
    print('background',n,k,max(abs(d)),p[-1],1/p[2*n+1],flush=True)
    with open(f'fixed{n}_{c}.dat','w') as f:
        for v in p: print(v.str(65,radius=False),file=f)
    return p
def flatten(par):
    (D,E),args=par
    def conv(v):
        if type(v) in (list,tuple):return [conv(t) for t in v]
        return float(v)
    return (np.array(D.tolist(),float),np.array(E.tolist(),float)),conv(args)
def jet(par,v):
    (D,E),args=par
    n=len(args);m=len(v)//n
    V=acb_mat(m,n,v).transpose()
    U=acb_mat(D)*V;W=acb_mat(E)*V
    return [[t for j in range(m) for t in [V[i,j],U[i,j],W[i,j]]] for i in range(n)]
def act(par,s,l,jets):
    return [t for block in zip(*[[sum(b*u for b,u in zip(row,js)) for row in local(s,l,*args)] for args,js in zip(par[1],jets)]) for t in block]
def refine(n,c,l,seed,num=0):
    par=params(n,c,True); dbl=flatten(par)
    idx=2*n if l else 0
    M=matrix(dbl,seed,l)
    dm=(matrix(dbl,seed+1,l)-matrix(dbl,seed-1,l))/2
    # null vector via bordered system
    u,sv,vh=np.linalg.svd(M,full_matrices=False)
    v=vh[-1].conj()
    idx=np.argmax(abs(v))
    v=v/v[idx]
    M[:,idx]=np.einsum("ij,j->i",dm,v)
    fac=lu_factor(M)
    v=list(map(acb,v));s=acb(seed)
    for k in range(16):
        res=act(par,s,l,jet(par,v))
        d=lu_solve(fac,np.array(res,complex))
        s=(s-complex(d[idx])).mid()
        d[idx]=0
        v=[(a-complex(b)).mid() for a,b in zip(v,d)]
        print(l,n,k,max(abs(d)),s,flush=True)
        if max(abs(d))<1e-48:break
    with open(f'mode{l}_{n}_{c}_{num}.dat','w') as f:
        for a in [s]+v: print(a.real.str(61,radius=False),a.imag.str(61,radius=False),file=f)
    if l==2:
        # equator Y=P2, m=(theta+i phi)/sqrt(2) in orthonormal frame
        H=v[0];J=v[n];Z=1/arb(open(f'fixed{n}_{c}.dat').readlines()[2*n+1].strip())
        print('normalization',idx,'Weyl PLC',abs(3*(H+J)/(4*Z**2)),abs(3*(H-J)/(4*Z**2)),flush=True)
if __name__=='__main__':
    ctx.prec=220
    l=int(sys.argv[1])
    roots=scan(40,9,l)
    seeds=[r for r in roots if 0<r.real<=(1 if l else 3)]
    print('input',seeds,flush=True)
    for n in map(int,sys.argv[2:]):
        if l==2:fixedbg(n,9)
        for j,r in enumerate(seeds):refine(n,9,l,r,j)
