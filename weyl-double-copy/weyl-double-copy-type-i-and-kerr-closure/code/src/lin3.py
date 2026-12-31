import sys; from lin import *
import sympy as sp, time, pickle
from sympy.polys.fields import field
from sympy.polys.solvers import solve_lin_sys
from sympy.polys.rings import ring
u=[G2[o,g] for o in 'peEP' for g in (f1,f2,f3,f4)]
FD={'p':f1,'e':f2,'E':f3,'P':f4}; M={'p':a*f3,'e':a*f4,'E':b*f1,'P':b*f2}
c1=lambda W:[D(o1,W[o2])-D(o2,W[o1])-com(o1,o2,W,sp.Integer(0),0,0) for o1,o2 in prs]
eqs=c1(FD)+comm(a,2,0)+comm(b,-2,0)
bgv=[r,rp,X]+([t,tp,R] if kerr else []); gens=bgv+[a,b,f1,f2,f3,f4]
K_=field(gens,sp.ZZ)[0]; t0=time.time()
Rg=ring(u,K_)[0]
rows=[]
for e in eqs:
    A,B=sp.linear_eq_to_matrix([e],u); rows.append(([K_.from_expr(sp.together(x)) for x in A],K_.from_expr(sp.together(-B[0]))))
rows=[list(A)+[B] for A,B in rows]; n=16; piv=[]; res=[]
rows=[rw for rw in rows]
for c in range(n):
    cand=[i for i,rw in enumerate(rows) if rw[c]!=0]; i=min(cand,key=lambda i:sum(len(z.numer)+len(z.denom) for z in rows[i] if z!=0)); P=rows.pop(i); iv=1/P[c]; P=[z*iv if z!=0 else z for z in P]
    rows=[[x-rw[c]*y if y!=0 else x for x,y in zip(rw,P)] if rw[c]!=0 else rw for rw in rows]; piv=[[x-q[c]*y if y!=0 else x for x,y in zip(q,P)] if q[c]!=0 else q for q in piv]; piv.append(P)
sol={}
for c,P in enumerate(piv): sol[u[c]]=-P[n]
con=[rw[n].numer for rw in rows if rw[n]!=0]; print('time',time.time()-t0,'constraints',len(con),[len(k) for k in con],flush=True)
for k in con: print(sp.factor(k.as_expr()))
pickle.dump(({str(k):v.as_expr() for k,v in sol.items()},[k.as_expr() for k in con]),open('sol_%s.pkl'%('kerr' if kerr else 's'),'wb'))
