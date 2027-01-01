# Source S for l=4 in null-derivative basis, exact rational arithmetic. M=1. (d*^2-dt^2-V4)Psi2 = S
import pickle, sympy as sp, time
from sympy import QQ, Rational as Q
from sympy.polys.rings import ring
from sympy.polys.fields import field
t0=time.time()
Fr,r=field('r',QQ)
f=1-2/r
names=['p']+['U%d'%i for i in range(1,8)]+['W%d'%i for i in range(1,8)]
Rg=ring(names,Fr); R=Rg[0]; g=Rg[1:]
p=g[0]; U={0:p}; W={0:p}
for i in range(1,8): U[i]=g[i]; W[i]=g[7+i]
def Vl(l):
    la=Fr(QQ((l-1)*(l+2),2)); return 2*f*(la**2*(la+1)*r**3+3*la**2*r**2+9*la*r+9)/(r**3*(la*r+3)**2)
V2=Vl(2);V4=Vl(4)
dr=lambda c: c.diff(r)
# derivation acting on coefficient (r) and generators
def deriv(e,rr,img):
    out=R(0)
    for mon,c in e.terms():
        dc=dr(c)*rr
        if dc: out+=R({mon:dc})
        for k,a in enumerate(mon):
            if a:
                m=list(mon); m[k]-=1; out+=R({tuple(m):c*a})*img[k]
    return out
# images: Du U_k=U_{k+1}; Du W_k = d_v^{k-1}(-V psi/4); and v.v.
imgU=[None]*15; imgV=[None]*15
imgU[0]=U[1]; imgV[0]=W[1]
mix=R(0)-p*(V2/4)
# need Dv on (r,p,W) to build recursively
imgV[7:7]=[]
for k in range(1,7): imgU[k]=U[k+1]; imgV[7+k]=W[k+1]
imgU[7]=R(0); imgV[14]=R(0)
def Du(e): return deriv(e,-f/2,imgU)
def Dv(e): return deriv(e, f/2,imgV)
cur=mix; imgU[8]=cur
for k in range(2,8):
    cur=Dv(cur); imgU[7+k]=cur
cur=mix; imgV[1]=cur
for k in range(2,8):
    cur=Du(cur); imgV[k]=cur
Dt=lambda e: Du(e)+Dv(e)
Dr=lambda e: (Dv(e)-Du(e))*(1/f)
la=Fr(2)
A=(la*(la+1)*r**2+3*la*r+6)/(r**2*(la*r+3)); B=(la*r**2-3*la*r-3)/(r*(r-2)*(la*r+3))
K=f*Dr(p)+A*p; Lam=2*la+6/r
H=(p*(3/r)-K)*(Lam/(2*f))+r*Dr(K); L=(Dr(Dt(p))+B*Dt(p))*r
T2,_=pickle.load(open('proj.pkl','rb')); mp=pickle.load(open('mp.pkl','rb'))
rs,Ms=sp.symbols('r M')
J={}
for n,F in (('H',H),('L',L),('K',K)):
    e=F
    for i in range(3):
        g2=e
        for j in range(3-i):
            J[f'{n}_{i}_{j}']=g2
            if j<2-i: g2=Dr(g2)
        if i<2: e=Dt(e)
def torf(x): 
    x=sp.together(x.subs(Ms,1)); n,d=sp.fraction(x); 
    ev=lambda q: sum((Fr(QQ(int(c.p),int(c.q)))*r**int(m[0]) for m,c in sp.Poly(q,rs).terms()),Fr(0))
    return ev(n)/ev(d)
def conv(expr,der=False):
    # polynomial in jets
    expr=sp.expand(expr); js=sorted([s for s in expr.free_symbols if s not in (rs,Ms)],key=str)
    P=sp.Poly(expr,*js); o=R(0)
    for m,c in P.terms():
        q=R(1)
        for s,a in zip(js,m):
            for _ in range(a): q*=J[str(s)]
        o+=q*torf(c)
    return o
S=R(0)
for k,c in mp.items():
    if c==0: continue
    if k.endswith('_r'): S-=Dr(conv(T2[k[:-2]]))*torf(c)
    else: S-=conv(T2[k])*torf(c)
print('terms',len(S),time.time()-t0)
def show(S):
    for mon,c in sorted(S.terms(),key=lambda z:(sum(a*(i if i<8 else i-7) for i,a in enumerate(z[0])),z[0])):
        nm='*'.join(n+('^%d'%a if a>1 else '') for n,a in zip(names,mon) if a)
        e=sp.factor(c.as_expr()); 
        # leading power at horizon & infinity
        n,d=sp.fraction(sp.together(e)); 
        oh=sp.Poly(n,rs).monoms() and (sp.Poly(sp.expand(n.subs(rs,rs+2)),rs).monoms()[-1][0]-sp.Poly(sp.expand(d.subs(rs,rs+2)),rs).monoms()[-1][0])
        oi=int(sp.degree(n,rs)-sp.degree(d,rs)); oh=int(oh)
        print(f'{nm:8s} hor f^{oh:+d} inf r^{oi:+d}  {e}')
show(S)
pickle.dump({m:str(c.as_expr()) for m,c in S.terms()},open('S.pkl','wb'))
print(time.time()-t0)
