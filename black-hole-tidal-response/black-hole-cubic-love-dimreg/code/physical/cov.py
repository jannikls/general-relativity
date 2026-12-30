"""STF design matrices for projections over the rationals."""
import sys,glob,os,itertools
from fractions import Fraction as F
from functools import lru_cache
from multiprocessing import Pool
import closed as CL
G={(0,1):2,(1,0):2,(2,2):1}
@lru_cache(None)
def tensor(t,l,m):
    H=CL.harm(l,m)
    if t=='E': n=sum(v*(-1)**(k[2]//2) for k,v in H.items());H={k:v/n for k,v in H.items()}
    else:
        a=CL.tide('B',l,m);raw=CL.harm(l,m)          # recover N from the z-component  A_3 = N (a-b) H, or from A_1
        if m: k=next(iter(a[2]));N=F(int(a[2][k].p),int(a[2][k].q))/((k[0]-k[1])*raw[k])
        else:
            k=next(k for k in raw if k[2]);kk=(k[0],k[1]+1,k[2]-1,0);N=None
            # A_1 coefficient: v*c/2 at (a,b+1,c-1) minus v'*a' from (a+1,b+1,c-2)
            v=raw[k]*F(k[2],2)-raw.get((k[0]+1,k[1]+1,k[2]-2,0),F(0))*(k[0]+1);N=F(int(a[0][kk].p),int(a[0][kk].q))/v
        H={k:v*N*F(l+1,2) for k,v in H.items()}
    T={}
    def rec(q,idx):
        if not q: return
        if len(idx)==l:
            v=q.get((0,0,0,0),0)
            if v: T[idx]=v
            return
        for i in range(3): rec(CL.d(q,i),idx+(i,))
    rec(H,());return T
def contract(spec,Ts):
    """spec: index strings; full contraction with the inverse metric in the (zeta,zetabar,z) basis"""
    env=[({},F(1))]
    for s,T in zip(spec,Ts):
        new={}
        for e,c in env:
            for idx,v in T.items():
                f=dict(e);w=c*v;ok=True
                for ch,i in zip(s,idx):
                    if ch in f:
                        g=G.get((f.pop(ch),i))
                        if g is None: ok=False;break
                        w*=g
                    else: f[ch]=i
                if ok:
                    k=tuple(sorted(f.items()));new[k]=new.get(k,0)+w
        env=[(dict(k),v) for k,v in new.items() if v]
    return sum((v for e,v in env if not e),F(0))
CH={
 'E2E2B2B2':[('ab','ab','cd','cd'),('ab','cd','ab','cd'),('comm',)],
 'B2B2B2B2':[('ab','ab','cd','cd')],
 'E2E2B3B3':[('ab','ab','ijk','ijk'),('ab','bc','aij','cij'),('ab','cd','abi','cdi')],
 'E3E3B2B2':[('ijk','ijk','ab','ab'),('aij','cij','ab','bc'),('abi','cdi','ab','cd')],
 'E2E2E3E3':[('ab','ab','ijk','ijk'),('ab','bc','aij','cij'),('ab','cd','abi','cdi')],
 'B2B2B3B3':[('ab','ab','ijk','ijk'),('ab','bc','aij','cij'),('ab','cd','abi','cdi')],
 'E2E2B2B4':[('ae','be','cd','abcd'),('ab','ce','ed','abcd')],
 'E2E3B2B3':[('ab','ijk','ab','ijk'),('ab','aij','bc','cij'),('ab','cij','bc','aij'),('ab','abi','cd','cdi'),('ab','cdi','cd','abi')],
}
def invs(ch,legs):
    Ts=[tensor(*q) for q in legs];sg={0:1,2:-1,4:1}[sum(q[0]=='B' for q in legs)];out=[]
    grp=[(q[0],q[1]) for q in legs]
    perms=[p for p in itertools.permutations(range(4)) if [grp[i] for i in p]==grp]
    for sp in CH[ch]:
        s=F(0)
        for p in perms:
            t=[Ts[i] for i in p]
            if sp==('comm',): s+=2*contract(('ab','bc','cd','da'),[t[0],t[1],t[2],t[3]])-2*contract(('ab','bc','cd','da'),[t[0],t[2],t[1],t[3]])
            else: s+=contract(sp,t)
        out.append(sg*s)
    return out
def solve(M,b):
    n=len(M[0]);R=[r[:]+[v] for r,v in zip(M,b)];row=0;piv=[]
    for c in range(n):
        q=next((i for i in range(row,len(R)) if R[i][c]),None)
        if q is None: continue
        R[row],R[q]=R[q],R[row];z=R[row][c];R[row]=[x/z for x in R[row]]
        for i in range(len(R)):
            if i!=row and R[i][c]: f=R[i][c];R[i]=[x-f*y for x,y in zip(R[i],R[row])]
        piv.append(c);row+=1
    return [R[i][n] for i in range(row)],all(r[n]==0 for r in R[row:]),row==n
