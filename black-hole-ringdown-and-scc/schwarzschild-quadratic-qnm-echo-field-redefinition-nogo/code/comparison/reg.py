# exact regularisation  Psi2 = Q + chi ;  S_chi = S - (d*^2-dt^2-V4)Q ; M=1
import pickle, sympy as sp, time, sys
from sympy import QQ
src=open('null.py').read().split("T2,_=pickle")[0]; exec(src)
rs=sp.Symbol('r')
Sd=pickle.load(open('S.pkl','rb'))
def torf(x):
    x=sp.together(sp.sympify(x)); n,d=sp.fraction(x)
    ev=lambda q: sum((Fr(QQ(int(c.p),int(c.q)))*r**int(m[0]) for m,c in sp.Poly(q,rs).terms()),Fr(0))
    return ev(n)/ev(d)
S=R({m:torf(c) for m,c in Sd.items()})
# (i) factorisation of the 1/f residue polynomial
x,y=sp.symbols('x y'); res=0
for m,c in S.terms():
    e=sp.together(c.as_expr()); v=sp.cancel(e*(rs-2)).subs(rs,2)
    if v!=0:
        a=[(i,k) for i,k in enumerate(m) if k]; mon=1
        for i,k in a: mon*= (x**i if i<8 else y**(i-7))**k
        res+=v*mon
print('residue polynomial at r=2 :',sp.factor(res))
Lop=lambda q: Du(Dv(q))*(-4)-q*V4
# (ii) ansatz
def mon_list():
    out=[]
    for a in range(0,4):
        for b in range(a,4):
            if a+b<=4: out.append(('UU',a,b))
    for a in range(1,3):
        for b in range(a,3): out.append(('UW',a,b))
    return out
def sym(kind,a,b):
    if kind=='UU':
        if a==b==0: return p*p
        s=(-1)**(a+b); return U[a]*U[b]+W[a]*W[b]*s
    s=(-1)**(a+b); 
    return U[a]*W[b] if a==b else U[a]*W[b]+U[b]*W[a]*s
terms=[]
for (k,a,b) in mon_list():
    if k=='UU': 
        for n in range(-1,4): terms.append(((k,a,b,n),sym(k,a,b)*r**n))
    else:
        for n in range(-1,5): terms.append(((k,a,b,n),sym(k,a,b)*r**n))
        terms.append(((k,a,b,'h'),sym(k,a,b)*(1/(r-2))))
L=[Lop(q) for _,q in terms]
mons=sorted(set(S.keys()).union(*[set(l.keys()) for l in L]))
def info(m):
    nu=[]; nw=[]
    for i,k in enumerate(m):
        if k: (nu if i<8 else nw).extend([i if i<8 else i-7]*k)
    return nu,nw
def maxinf(m):   # allowed leading power at infinity for outgoing waves (W_b ~ r^-(b+1))
    nu,nw=info(m)
    if len(nw)==0: return -2
    if len(nw)==1 and len(nu)==1: return nw[0]-1 if nu[0]>0 else -2   # p*W_b: symmetric partner of p*U_b
    return -2
def laurent_inf(c,lo):  # coefficients of r^k for k>lo
    n=sp.Poly(c.numer.as_expr(),rs) if c else sp.Poly(0,rs); d=sp.Poly(c.denom.as_expr(),rs) if c else sp.Poly(1,rs)
    N=n.all_coeffs(); Dn=d.all_coeffs(); top=n.degree()-d.degree(); out={}
    if n.is_zero: return out
    N=N+[0]*60; k=top; cur=N
    while k>lo:
        q=cur[0]/Dn[0]; out[k]=q
        cur=[cur[i]-(q*Dn[i] if i<len(Dn) else 0) for i in range(len(cur))][1:]; k-=1
    return out
def laurent_h(c,hi=1): # coefficients of (r-2)^k, k<hi
    if not c: return {}
    n=sp.Poly(sp.expand(c.numer.as_expr().subs(rs,rs+2)),rs).all_coeffs()[::-1]; d=sp.Poly(sp.expand(c.denom.as_expr().subs(rs,rs+2)),rs).all_coeffs()[::-1]
    vn=next(i for i,z in enumerate(n) if z!=0); vd=next(i for i,z in enumerate(d) if z!=0)
    n=n[vn:]+[0]*20; d=d[vd:]+[0]*20; k=vn-vd; out={}; ser=[]
    j=0
    while k<hi:
        s=n[j]-sum(ser[i]*d[j-i] for i in range(j)); s=s/d[0]; ser.append(s); out[k]=s; k+=1; j+=1
    return out
rows=[];rhs=[]
zero=Fr(0)
for m in mons:
    cs=[l.get(m,zero) for l in L]; s0=S.get(m,zero)
    for F in (lambda c: laurent_inf(c,maxinf(m)), laurent_h):
        es=[F(c) for c in cs]; e0=F(s0)
        for k in set(e0).union(*[set(e) for e in es]):
            rows.append([e.get(k,0) for e in es]); rhs.append(e0.get(k,0))
print('eqs',len(rows),'unknowns',len(terms))
from flint import fmpq_mat,fmpq
q=lambda z: fmpq(int(sp.Rational(z).p),int(sp.Rational(z).q))
Ag=fmpq_mat([[q(z) for z in rw]+[q(b)] for rw,b in zip(rows,rhs)])
E_,rk=Ag.rref(); n=len(terms); piv=[]; ok=True
for i in range(rk):
    j=next(j for j in range(n+1) if E_[i,j]!=0); piv.append(j)
    if j==n: ok=False
print('rank',rk,'consistent',ok)
if not ok: sys.exit()
sol=[sp.S(0)]*n
for i,j in enumerate(piv): sol[j]=sp.Rational(int(E_[i,n].p),int(E_[i,n].q))
print('free',[terms[j][0] for j in range(n) if j not in piv])
Qr=R(0)
for (k,t_),c in zip(terms,sol):
    if c!=0: Qr+=t_*Fr(QQ(c.p,c.q)); print(k,c)
Sx=S-Lop(Qr)
def show(S):
    for mon,c in S.terms():
        nm='*'.join(n+('^%d'%a if a>1 else '') for n,a in zip(names,mon) if a)
        e=c.as_expr(); n,d=sp.fraction(sp.together(e)); s=lambda z: sp.Poly(sp.expand(z.subs(rs,rs+2)),rs).monoms()[-1][0]
        print(f'{nm:8s} hor f^{int(s(n)-s(d)):+d} inf r^{int(sp.degree(n,rs)-sp.degree(d,rs)):+d} allowed {maxinf(mon):+d}')
show(Sx)
pickle.dump(({m:str(c.as_expr()) for m,c in Sx.terms()},{m:str(c.as_expr()) for m,c in Qr.terms()}),open('Schi.pkl','wb'))
print(time.time()-t0)
