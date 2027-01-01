# find the l=4 even master equation source as a linear combination of Ricci sources (off-shell identity)
import sympy as sp, pickle, time
from sympy import Rational as Q
t0=time.time()
t,r,M=sp.symbols('t r M'); f=1-2*M/r; l=4; la=Q((l-1)*(l+2),2); L=l*(l+1)
names=['A','H','L','K']  # H0,H2,H1,K
J={n:{(i,j):sp.Symbol(f'{n}_{i}_{j}') for i in range(6) for j in range(6)} for n in names}
inv={s:(n,k) for n in J for k,s in J[n].items()}
def D(e,x):
    o=sp.diff(e,x) if x==r else sp.S(0)
    for s in e.free_symbols:
        if s in inv:
            n,(i,j)=inv[s]; o+=sp.diff(e,s)*J[n][(i+1,j) if x==t else (i,j+1)]
    return o
# linear Ricci of RW-gauge l=4: compute by direct 4D with Y=sin^4 e^{4i ph}
th,ph=sp.symbols('th ph'); X=[t,r,th,ph]
def D4(e,x):
    if x in (th,ph): return sp.diff(e,x)
    return D(e,x)
s=sp.sin(th); Y=s**4*sp.exp(4*sp.I*ph)
A0,H0,L0,K0=[J[n][(0,0)] for n in names]
g0=sp.diag(-f,1/f,r**2,r**2*s**2); gi=g0.inv()
h=sp.zeros(4); h[0,0]=f*A0*Y; h[1,1]=H0*Y/f; h[0,1]=h[1,0]=L0*Y; h[2,2]=r**2*K0*Y; h[3,3]=r**2*s**2*K0*Y
G=[[[sp.simplify(gi[c,c]*(sp.diff(g0[c,a],X[b])+sp.diff(g0[c,b],X[a])-sp.diff(g0[a,b],X[c]))/2) for b in range(4)] for a in range(4)] for c in range(4)]
nh=[[[D4(h[a,b],X[c])-sum(G[d][c][a]*h[d,b]+G[d][c][b]*h[a,d] for d in range(4)) for c in range(4)] for b in range(4)] for a in range(4)]
C=[[[sp.expand(gi[c,c]*(nh[c][b][a]+nh[c][a][b]-nh[a][b][c])/2) for b in range(4)] for a in range(4)] for c in range(4)]
def cd(c,a,b,e): return D4(C[c][a][b],X[e])+sum(G[c][e][d]*C[d][a][b]-G[d][e][a]*C[c][d][b]-G[d][e][b]*C[c][a][d] for d in range(4))
R1=lambda a,b: sp.expand(sum(cd(c,a,b,c)-cd(c,a,c,b) for c in range(4)))
e=sp.exp(4*sp.I*ph); b4=sp.pi/4; hp=sp.pi/2
ev=lambda x,q: sp.expand(sp.powsimp(sp.expand(x/e))).subs(th,q)
T={}
T['tt']=ev(R1(0,0),hp);T['tr']=ev(R1(0,1),hp);T['rr']=ev(R1(1,1),hp)
T['tA']=ev(R1(0,3),hp)/(4*sp.I);T['rA']=ev(R1(1,3),hp)/(4*sp.I)
Yf=s**4; Dtt=(sp.diff(Yf,th,2)+Q(L,2)*Yf).subs(th,b4); Dpp=(-16*Yf+s*sp.cos(th)*sp.diff(Yf,th)+Q(L,2)*s**2*Yf).subs(th,b4)
P,N=sp.symbols('P N')
sol=sp.solve([r**2*P*Q(1,4)+N*sp.simplify(Dtt)-ev(R1(2,2),b4), r**2*P*Q(1,8)+N*sp.simplify(Dpp)-ev(R1(3,3),b4)],[P,N],dict=True)[0]
T['P']=sp.expand(sol[P]);T['N']=sp.expand(sol[N])
print('l=4 linear Ricci',time.time()-t0,'N:',T['N'])
Lam=2*la+6*M/r
Psi=2*r/L*(K0+2*f/Lam*(H0-r*J['K'][(0,1)]))
V=2*f*(la**2*(la+1)*r**3+3*la**2*M*r**2+9*la*M**2*r+9*M**3)/(r**3*(la*r+3*M)**2)
E=f*D(f*D(Psi,r),r)-D(D(Psi,t),t)-V*Psi       # (d_r*^2-d_t^2-V)Psi
basis={'tt':T['tt'],'rr':T['rr'],'rA':T['rA'],'P':T['P'],'N':T['N'],'tt_r':D(T['tt'],r),'rr_r':D(T['rr'],r),'P_r':D(T['P'],r),'N_r':D(T['N'],r),'rA_r':D(T['rA'],r),'tr_t':D(T['tr'],t),'tA_t':D(T['tA'],t),'N_rr':D(D(T['N'],r),r),'N_tt':D(D(T['N'],t),t),'P_tt':D(D(T['P'],t),t)}
keys=list(basis); cs=sp.symbols('c0:%d'%len(keys))
expr=sp.expand(E-sum(c*basis[k] for c,k in zip(cs,keys)))
jv=sorted([x for x in expr.free_symbols if x in inv],key=str)
eqs=[sp.together(sp.diff(expr,x)) for x in jv]
sol=sp.solve(eqs,cs,dict=True)
print('solutions',len(sol)); sol=sol[0]
free=set().union(*[v.free_symbols for v in sol.values()])&set(cs); print('free',free)
res={k:sp.factor(sol.get(c,c).subs({x:0 for x in free})) if c not in free else sp.S(0) for c,k in zip(cs,keys)}
chk=sp.simplify(sp.expand(E-sum(res[k]*basis[k] for k in keys))); print('check',chk)
for k in keys: print(k,res[k])
pickle.dump(res,open('mp.pkl','wb')); print(time.time()-t0)
