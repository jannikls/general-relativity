# Second-order vacuum source for (2,2)x(2,2)->(4,4), even parity, RW gauge, from the exact metric.
# g = g0 + lam*h1 ; h1 = RW-gauge even l=2 m=2 with H0=H2=H, H1, K (functions of t,r), Y=sin^2 th e^{2 i ph}
import sympy as sp, pickle, sys
t,r,th,ph,M,lam=sp.symbols('t r th ph M lam')
X=[t,r,th,ph]
f=1-2*M/r
N=4 # max derivs
# jets: H[i][j] = d_t^i d_r^j H
def jets(n): return {(i,j):sp.Symbol(f'{n}_{i}_{j}') for i in range(6) for j in range(6)}
J={n:jets(n) for n in 'HLK'}   # H, L=H1, K
inv={s:(n,k) for n in J for k,s in J[n].items()}
def D(e,x):
    out=sp.diff(e,x)
    if x in (t,r):
        for s in e.free_symbols:
            if s in inv:
                n,(i,j)=inv[s]; out+=sp.diff(e,s)*J[n][(i+1,j) if x==t else (i,j+1)]
    return out
Y=sp.sin(th)**2*sp.exp(2*sp.I*ph)
H,L,K=[J[n][(0,0)] for n in 'HLK']
g0=sp.diag(-f,1/f,r**2,r**2*sp.sin(th)**2)
h=sp.zeros(4)
h[0,0]=f*H*Y; h[1,1]=H*Y/f; h[0,1]=h[1,0]=L*Y; h[2,2]=r**2*K*Y; h[3,3]=r**2*sp.sin(th)**2*K*Y
gi=g0.inv()
# Christoffel of g0, and tensor C1,C2 (difference) : Gamma = G0 + lam C1 + lam^2 C2
def lower(gm): # Gamma_{c,ab}
    dg=[[[D(gm[a,b],X[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    return [[[ (dg[c][a][b]+dg[c][b][a]-dg[a][b][c])/2 for b in range(4)] for a in range(4)] for c in range(4)]
G0l=lower(g0); G0=[[[sp.simplify(gi[c,c]*G0l[c][a][b]) for b in range(4)] for a in range(4)] for c in range(4)]
def cov2(hh): # nabla_c h_ab
    return [[[D(hh[a,b],X[c])-sum(G0[d][c][a]*hh[d,b]+G0[d][c][b]*hh[a,d] for d in range(4)) for c in range(4)] for b in range(4)] for a in range(4)]
ex=lambda e: sp.expand(sp.powsimp(sp.expand(e)))
nh=cov2(h); nh=[[[ex(sp.simplify(nh[a][b][c])) if nh[a][b][c]!=0 else sp.S(0) for c in range(4)] for b in range(4)] for a in range(4)]
# S_cab = 1/2(n_a h_cb + n_b h_ca - n_c h_ab)
S=[[[ (nh[c][b][a]+nh[c][a][b]-nh[a][b][c])/2 for b in range(4)] for a in range(4)] for c in range(4)]
C1=[[[ex(gi[c,c]*S[c][a][b]) for b in range(4)] for a in range(4)] for c in range(4)]
hu=gi*h*gi
C2=[[[ex(-sum(hu[c,d]*S[d][a][b] for d in range(4))) for b in range(4)] for a in range(4)] for c in range(4)]
def covd(T,c,a,b,e): # nabla_e T^c_ab
    if True:
        return D(T[c][a][b],X[e])+sum(G0[c][e][d]*T[d][a][b]-G0[d][e][a]*T[c][d][b]-G0[d][e][b]*T[c][a][d] for d in range(4))
def ric(T,a,b): return sum(covd(T,c,a,b,c)-covd(T,c,a,c,b) for c in range(4))
def quad(a,b): return sum(C1[c][c][d]*C1[d][a][b]-C1[c][b][d]*C1[d][a][c] for c in range(4) for d in range(4))
R1=sp.zeros(4);R2=sp.zeros(4)
for a in range(4):
    for b in range(a,4):
        R1[a,b]=R1[b,a]=ex(ric(C1,a,b)); R2[a,b]=R2[b,a]=ex(ric(C2,a,b)+quad(a,b))
pickle.dump((R1,R2),open('ricci.pkl','wb')); print('done')
