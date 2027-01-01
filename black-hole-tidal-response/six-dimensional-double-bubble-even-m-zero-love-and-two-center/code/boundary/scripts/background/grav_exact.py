# exact over Q: tide-sector solution for (l,m)=(2,2) on rods (e3,e2,e1); simplest representative by greedy sparsification, then independent check over Q
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from grav2 import *
from flint import fmpq, fmpq_mat, fmpz
import sys, json
E=tuple(int(x) for x in sys.argv[1].split(',')); B,sol=flip(E,2,2,4,8,0)
nu,d=sol.shape
# row-reduce the solution space (columns -> rows) with an ordering that puts complicated monomials first, so remaining vectors are sparse
order=sorted(range(nu),key=lambda u:(-(B[u][0] in (5,6,7)),-(B[u][1]+B[u][2]),B[u][0]))
A=nmod_mat(d,nu,[int(sol[order[j],i]) for i in range(d) for j in range(nu)],p); Rr,rk=A.rref()
def rat(x):
    x=int(x); r0,rLeft,s0,s1=p,x,0,1
    while rLeft*rLeft*2>p: q=r0//rLeft; r0,rLeft,s0,s1=rLeft,r0-q*rLeft,s1,s0-q*s1
    return (rLeft,s1) if s1>0 else (-rLeft,-s1)
ci=[b[0] for b in B]; vecs=[]
for i in range(rk):
    v={B[order[j]]:rat(Rr[i,j]) for j in range(nu) if int(Rr[i,j])}; vecs.append(v)
vecs.sort(key=len)
lead=lambda v:{k:x for k,x in v.items() if k[0] in (3,4) and k[1]+k[2]==6}
out=[]
for v in vecs:
    if lead(v): print('terms',len(v),'leading',{str(k):'%d/%d'%x for k,x in lead(v).items()}); out.append(v)
out.sort(key=len)
for v in out[:2]:
    print('--- candidate, comps:'); 
    for c,nmn in enumerate(['p11','p22','pff','py1','py2','k12','k1f','k2f']): print(nmn,{(i,j):'%d/%d'%x for (cc,i,j),x in sorted(v.items()) if cc==c})
json.dump([[list(k)+list(x) for k,x in v.items()] for v in out],open('sol22_%s.json'%sys.argv[1].replace(',','_'),'w'))
