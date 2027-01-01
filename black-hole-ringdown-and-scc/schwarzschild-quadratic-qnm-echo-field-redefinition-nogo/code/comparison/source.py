import sympy as sp, pickle, time
from sympy import Rational as Q
t0=time.time()
R1,R2=pickle.load(open('ricci.pkl','rb'))
t,r,th,ph,M=sp.symbols('t r th ph M'); f=1-2*M/r
# --- project onto l=4,m=4 : Z=sin^4 e^{4i ph}
def proj(R,l,order):
    s=sp.sin(th); e=sp.exp(2*sp.I*ph*order); Y=s**(2*order)*e; p=2*order; m=2*order
    ev=lambda x,th0: sp.expand(sp.powsimp(sp.expand(x/e))).subs(th,th0)
    a=sp.pi/2; b=sp.pi/4
    out={}
    Z=lambda th0:(s**p).subs(th,th0)
    for n,(i,j) in dict(tt=(0,0),tr=(0,1),rr=(1,1)).items():
        out[n]=ev(R[i,j],a)/Z(a); assert sp.expand(sp.simplify(ev(R[i,j],b)/Z(b)-out[n]))==0,n
    for n,i in dict(tA=0,rA=1).items():
        out[n]=ev(R[i,3],a)/(sp.I*m*Z(a)); 
        assert sp.expand(sp.simplify(ev(R[i,2],b)/sp.diff(s**p,th).subs(th,b)-out[n]))==0,n
    # AB: r^2 P Om_AB Y + N (D_A D_B + l(l+1)/2 Om) Y
    L=l*(l+1); 
    Yf=s**p
    Dtt=sp.diff(Yf,th,2)+Q(L,2)*Yf; Dpp=-m**2*Yf+s*sp.cos(th)*sp.diff(Yf,th)+Q(L,2)*s**2*Yf
    Dtp=sp.I*m*(sp.diff(Yf,th)-sp.cos(th)/s*Yf)
    P,N=sp.symbols('P N')
    e1=ev(R[2,2],b); e2=ev(R[3,3],b); e3=ev(R[2,3],b)
    sol=sp.solve([r**2*P*Yf.subs(th,b)+N*sp.simplify(Dtt.subs(th,b))-e1, r**2*P*(s**2*Yf).subs(th,b)+N*sp.simplify(Dpp.subs(th,b))-e2],[P,N],dict=True)[0]
    out['P']=sp.expand(sp.simplify(sol[P])); out['N']=sp.expand(sp.simplify(sol[N]))
    assert sp.expand(sp.simplify(out['N']*Dtp.subs(th,b)-e3))==0
    return out
T2=proj(R2,4,2); print('projected',time.time()-t0,{k:len(sp.Add.make_args(v)) for k,v in T2.items()})
T1=proj(R1,2,1)
# --- first-order reconstruction from Zerilli-Moncrief Psi (l=2)
psi={(i,j):sp.Symbol(f'p_{i}_{j}') for i in range(9) for j in range(12)}; ip={s:k for k,s in psi.items()}
def V(l):
    la=Q((l-1)*(l+2),2); return 2*f*(la**2*(la+1)*r**3+3*la**2*M*r**2+9*la*M**2*r+9*M**3)/(r**3*(la*r+3*M)**2)
def D(e,x):
    o=sp.diff(e,x) if x==r else sp.S(0)
    for s in e.free_symbols:
        if s in ip: i,j=ip[s]; o+=sp.diff(e,s)*psi[(i+1,j) if x==t else (i,j+1)]
    return o
la=2; P0=psi[(0,0)]
A=(la*(la+1)*r**2+3*la*M*r+6*M**2)/(r**2*(la*r+3*M)); B=(la*r**2-3*la*M*r-3*M**2)/(r*(r-2*M)*(la*r+3*M))
K=f*psi[(0,1)]+A*P0
Lam=2*la+6*M/r
H=Lam/(2*f)*(3/r*P0-K)+r*D(K,r)       # from Psi=(2r/6)[K+2f/Lam (H-rK')]
L=r*psi[(1,1)]+r*B*psi[(1,0)]
# on shell reduction: psi_tt = f(f psi_r)_r - V psi
Vl=V(2)
def onshell(e):
    e=sp.expand(e)
    while True:
        s=[x for x in e.free_symbols if x in ip and ip[x][0]>=2]
        if not s: return sp.expand(e)
        sub={}
        for x in s:
            i,j=ip[x]; w=f*(sp.diff(f,r)*psi[(0,1)]+f*psi[(0,2)])-Vl*P0
            for _ in range(j): w=D(w,r)
            w=w.xreplace({psi[(0,k)]:psi[(i-2,k)] for k in range(12)}); sub[x]=w
        e=sp.expand(e.xreplace(sub))
def jets(F):
    d={}
    for i in range(4):
        e=F
        for _ in range(i): e=D(e,t)
        for j in range(4):
            d[(i,j)]=onshell(e); e=D(e,r)
            if i+j>=3: break
    return d
JH,JL,JK=jets(H),jets(L),jets(K)
sub={}
for n,JJ in (('H',JH),('L',JL),('K',JK)):
    for k,v in JJ.items(): sub[sp.Symbol(f'{n}_{k[0]}_{k[1]}')]=v
pt={M:1}
for k,v in T1.items():
    z=sp.together(sp.expand(v.xreplace(sub)).subs(M,1)); z=sp.simplify(z); assert z==0,(k,z)
print('first-order vacuum eqs OK (reconstruction verified)',time.time()-t0)
pickle.dump((T2,sub),open('proj.pkl','wb'))
