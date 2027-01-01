if not __debug__: raise SystemExit("Disable optimized Python before verification")
# fit4.py : tr a_3, tr a_4 on Kerr (random M,a,r,x in F_p) against {Psi^3,Box Psi^2} and {|Psi|^4,Re Psi^4,Box Re Psi^3,Box^2 Re Psi^2}
import sympy as sp,random,sys
from flint import nmod_mat,nmod,fmpq
from tst import *
r,x,M,a=sp.symbols('r x M a'); Sg=r**2+a**2*x**2; Dl=r**2-2*M*r+a**2
def reim(k): # Re of (M/(r-iax)^3)^k as rational function
    e=sp.expand((r+sp.I*a*x)**(3*k)); return M**k*sp.expand(sp.re(e.subs({}) ) if False else sum(sp.Poly(e,sp.I).coeff_monomial(sp.I**j)*(1 if j%4==0 else -1 if j%4==2 else 0) for j in range(0,1)))/Sg**(3*k)
rr,xx,aa=sp.symbols('rr xx aa',real=True)
def Re(k): return (M**k*sp.re(sp.expand((rr+sp.I*aa*xx)**(3*k)))).subs({rr:r,xx:x,aa:a})/Sg**(3*k)
box=lambda f:(sp.diff(Dl*sp.diff(f,r),r)+sp.diff((1-x**2)*sp.diff(f,x),x))/Sg
B3=[Re(3),box(Re(2))]; b2=sp.together(B3[1]); B4=[M**4/Sg**6,Re(4),box(Re(3)),box(b2)]
def ev(e,sub):
    n,d=e; return n(*sub)%p*pow(int(d(*sub))%p,-1,p)%p
L=lambda e:tuple(sp.lambdify((r,x,M,a),q,'math') for q in sp.fraction(sp.together(e)))
B3=[L(e) for e in B3]; B4=[L(e) for e in B4]
def rat(v,p=p):
    v=int(v)%p; r0,remone,s0,s1=p,v,0,1
    while remone*remone*2>p: q=r0//remone; r0,remone,s0,s1=remone,r0-q*remone,s1,s0-q*s1
    return F(remone,s1)
rows=[]
for k in range(16):
    m_,a_=random.randrange(1,p),random.randrange(1,p); R=run(0,4,1,k+1,m_,a_,7)[0]; sub=(R['q'][0],R['q'][1],m_,a_); rows.append((R,sub))
for b,nm in enumerate(('scalar','vector','Dirac(4 comp)')):
    assert all(R[b][0]==0 for R,_ in rows)
    k2=[int(R[b][1])*pow(ev(L(Re(2)),sub)*48%p,-1,p)%p for R,sub in rows]; print(nm,'tr a_2 / Riem^2 =',rat(k2[0]),len(set(k2))==1)
    for n,Bs in ((3,B3),(4,B4)):
        K=len(Bs); T=[[ev(e,sub) for e in Bs] for _,sub in rows]; y=[R[b][n-1] for R,_ in rows]
        A=nmod_mat(K,K,sum(T[:K],[]),p); Y=nmod_mat(K,1,y[:K],p); c=[int(v) for v in A.solve(Y).entries()]
        ok=all(sum(ci*t for ci,t in zip(c,T[i]))%p==y[i] for i in range(16)); print('  n=%d'%n,[str(rat(v)) for v in c],'all 16 points exact:',ok)
