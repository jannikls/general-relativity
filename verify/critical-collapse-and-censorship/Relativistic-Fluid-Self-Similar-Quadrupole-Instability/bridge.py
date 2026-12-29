import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Exact comparison. Run as a standalone process.
Reuse the coordinate 4D connection and curvature implementation in a comoving
coordinate chart. No imports of the inherited GMG or scaled equation modules.
Feed the actual polar numerators into the resulting tensor equations.
"""
import ast,sys
from pathlib import Path
import sympy as S
import phase1_raw as raw
from itertools import product
a,b,r,m,Y,Z,q=raw.a,raw.b,raw.r,raw.m,raw.Y,raw.Z,raw.q
idx=range(4)
U,W,mu,nu,D,mp,nd,np,alpha,beta=S.symbols('U W mu nu D mp nd np alpha beta')
g=1+q
mass=(r**-2+U**2-W**2)/2
# Derivatives in the background coordinates. alpha,beta are gauge jets.
t={r:r*U,a:a*alpha,b:b*mu,D:-g*D*(mu+2*U),
   U:-q*D/2-U**2+nu*W-mass,W:U*(nu-W),
   nu:nd,mu:np-mu**2+nu**2+2*mass-g*D/2,beta:mp-mu*beta+nu*mu}
p={r:r*W,a:a*nu,b:b*beta,D:-g*D*nu/q,
   U:W*(mu-U),W:-D/2-W**2+U*mu+mass,mu:mp,nu:np,
   alpha:nd+mu*nu-nu*alpha}
def jet(z):
    x,i,j,h,k,l=S.symbols(' '.join(z+u for u in ('','t','p','tt','pt','pp')))
    t.update({x:i,i:h,j:k-mu*j+nu*i})
    p.update({x:j,i:k,j:l})
    return x,i,j,h,k,l
K,Kt,Kp,Ktt,Kpt,Kpp=jet('K')
C,Ct,Cp,Ctt,Cpt,Cpp=jet('C')
P,Pt,Pp,Ptt,Ppt,Ppp=jet('P')
o,ot,op,*_=jet('o')
w,wt,wp,*_=jet('w')
v,vt,vp,*_=jet('v')
eta=jet('eta')[0]
def d(x,i):
    if i==3 or not x:return S.S.Zero
    if i==2:return x.diff(m)
    z=t if i==0 else p
    return (a if i==0 else b)*sum(z[u]*x.diff(u) for u in x.free_symbols if u in z)
raw.diff=d
M=raw.M
I=raw.I
F=C+K
def assemble(e):
    N=S.diag(a*a*(F-2*e),b*b*F,r*r*K/Z,r*r*Z*K)*Y
    N[0,1]=N[1,0]=-a*b*P*Y
    O=-I*N*I
    E=raw.raise1(I,raw.gamma(N))
    E1=raw.raise1(O,raw.gamma(M))
    raw.C=raw.raise1(I,raw.gamma(M))
    raw.E={k:S.cancel(E[k]+E1[k]) for k in E}
    return N,O
def normal(y):
    return S.expand(S.together(y).as_numer_denom()[0])
def check(title,*expr):
    for i,x in enumerate(expr):
        v=normal(x)
        if v!=0:raise ValueError((title,i,S.factor(v)))
    print('PASS',title,len(expr),flush=True)
def Ric(i,j,h):
    return S.cancel(sum(raw.ri(k,i,k,j)[h] for k in idx))
assemble(eta)
check('trace-free angular constraint',Z*Ric(2,2,1)-Ric(3,3,1)/Z+3*eta*Z)
N,O=assemble(0)
R0=S.Matrix(4,4,lambda i,j:Ric(i,j,0))
R1=S.Matrix(4,4,lambda i,j:Ric(i,j,1))
U0=S.Matrix([-a,0,0,0])
U1=S.Matrix([a*F*Y/2,b*(w-P/2)*Y,v*3*m,0])
T=D*(g*U0*U0.T+q*M)
T1=D*(g*(U1*U0.T+U0*U1.T)+q*N)+o*Y*T
check('background',*(R0-M*(I*R0).trace()/2-T))
Ein=R1-N*(I*R0).trace()/2-M*((I*R1+O*R0).trace())/2-T1
def div(G,J):
    for h in idx:
        yield sum(d(J[i,h],i) for i in idx)+sum(
            raw.C[i,i,k]*J[k,h]-raw.C[k,i,h]*J[i,k]+
            raw.E[i,i,k]*G[k,h]-raw.E[k,i,h]*G[i,k] for i,k in product(idx,repeat=2))
check('background Euler',*div(S.zeros(4),I*T))
# Reconstruct evolution directly by eliminating the coordinate equations.
# Independent of the inherited expressions, including the signs of both sources.
def isolate(eq,x):
    n=normal(eq)
    z=n.coeff(x)
    assert z!=0
    return S.cancel(-n.subs(x,0)/z)
sub={}
for i,j,h in [(1,2,Pt),(0,2,v),(0,0,o),(0,1,w),(1,1,Ktt)]:
    sub[h]=isolate(Ein[i,j].xreplace(sub),h)
sub[Ppt]=S.expand(d(sub[Pt],1)/b)
sub[Ctt]=isolate(Ein[2,2].xreplace(sub),Ctt)
for var in sub:print(var,'=',sub[var],flush=True)
check('Einstein components',*[Ein[i,j].xreplace(sub) for i in idx for j in range(i,4)])
third,cross=S.symbols('third cross')
p[Kpp]=third
p[Kpt]=cross
t[Kpp]=S.expand(d(t[Kp],1)/b-mu*Kpp+nu*t[Kp])
t[Kpt]=S.expand(d(sub[Ktt],1)/b-mu*Kpt+nu*Ktt)
for h in [o,v,w]:
    for table,i,scale in [(p,1,b),(t,0,a)]:
        sub[table[h]]=S.cancel(d(sub[h],i)/scale).xreplace(sub)
check('Euler components',*[e.xreplace(sub) for e in div(I*T,O*T+I*T1)])
for sign in [-1,1]:
    ray=[1/a,sign/b]
    expr=sum(ray[i]*ray[j]*weight*sum(M[i,k]*raw.ri(k,h,j,h)[1]+N[i,k]*raw.ri(k,h,j,h)[0]
                   for k in idx) for i,j in product(range(2),repeat=2) for h,weight in [(2,Z),(3,-1/Z)])
    check('Weyl '+str(sign),expr+3*Z*(F-sign*P))
# Substitute the actual target five rows in the three eliminated evolutions.
def compare(q0,s,z,a0,h,n,m0,L,H,da,dN,k,B,c0,M,P0,sk,sb,sc,sm,sp):
    X=q*z
    Y=S.symbols('Yscale')
    N=z*n
    b0=s*(1-a0)
    v0=L+a0*(q*N-1)
    w0=q*a0*N-1
    mpnd=-2*q*da/g+(L+w0)*m0-q*a0*(q*N-1)*N+(1-q)*dN
    ze=1+X*(2*h*H-a0*a0)
    env={U:Y*a0,W:1,mu:Y*m0,nu:q*N,mp:Y*mpnd,nd:0,D:2*X*h,
         K:X*k,C:X**2*c0,P:X*Y*P0,Kp:X*B,Cp:X**2*M,Pp:X*Y*sp,
         Kt:X*Y*(B+b0*k),Ct:X**2*Y*(M+b0*c0),Pt:X**2*(sp+b0*P0),
         Kpp:X*(sb+w0*B),Cpp:X**2*(sm+w0*M)}
    for u,mult,f,df,ddf in [(Ktt,X,k,B,sb),(Ctt,X**2,c0,M,sm)]:
        env[u]=mult*X*(ddf+2*b0*df-s*da*f+b0*b0*f+v0*(df+b0*f))
    out=[sk-B,sc-M]
    for j in [Pt,Ktt,Ctt]:
        e=(j-sub[j]).xreplace(env)
        poly=S.Poly(S.together(e).as_numer_denom()[0],Y)
        val=sum(k*Y**(i%2)*X**(i//2) for (i,),k in poly.terms())
        out.append(val.subs({r**2:1/ze,S.Symbol('xi'):X}))
    check('actual R_p R_b R_m from coordinate jets',*out)
    return [S.S.Zero]*5
target=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parent)/'ori_piran_matched_raw.py'
wave=next(e for e in ast.parse(target.read_text()).body if isinstance(e,ast.FunctionDef) and e.name=='wave')
env=dict(S=S,check=check,equations=compare)
exec(compile(ast.Module(body=[wave],type_ignores=[]),str(target),'exec'),env)
env['wave']()
