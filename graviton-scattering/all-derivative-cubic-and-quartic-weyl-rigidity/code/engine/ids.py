if not __debug__: raise SystemExit(90)
# (1) C.Box C = kappa C^3 on vacuum; (2) conformal covariance of I_1; both on homogeneous diagonal metrics, exact.
import sympy as sp; from itertools import product
t=sp.symbols('t',positive=True); X=(t,)+sp.symbols('x y z'); R=range(4)
import sys
sm=sp.cancel if sys.argv[1]=='conf' else sp.simplify
def geom(d):
    g=sp.diag(*d); gi=g.inv(); G=[[[sum(gi[a,e]*(sp.diff(g[e,b],X[c])+sp.diff(g[e,c],X[b])-sp.diff(g[b,c],X[e])) for e in R)/2 for c in R] for b in R] for a in R]
    Ru=lambda a,b,c,e:sp.diff(G[a][e][b],X[c])-sp.diff(G[a][c][b],X[e])+sum(G[a][c][f]*G[f][e][b]-G[a][e][f]*G[f][c][b] for f in R)
    Rm={(a,b,c,e):sm(g[a,a]*Ru(a,b,c,e)) for a,b,c,e in product(R,repeat=4)}; Ric=[[sm(sum(gi[a,a]*Rm[a,b,a,c] for a in R)) for c in R] for b in R]; S=sm(sum(gi[a,a]*Ric[a][a] for a in R))
    C={(a,b,c,e):sm(Rm[a,b,c,e]-(g[a,c]*Ric[b][e]-g[a,e]*Ric[b][c]-g[b,c]*Ric[a][e]+g[b,e]*Ric[a][c])/2+S*(g[a,c]*g[b,e]-g[a,e]*g[b,c])/6) for a,b,c,e in product(R,repeat=4)}
    return g,gi,G,Ric,S,C
def cov(T,n,G): return {(e,)+I:sm(sp.diff(T[I],X[e])-sum(G[f][e][I[k]]*T[I[:k]+(f,)+I[k+1:]] for k in range(n) for f in R if G[f][e][I[k]]!=0)) for e in R for I in product(R,repeat=n)}
up=lambda T,I,gi:T[I]*gi[I[0],I[0]]*gi[I[1],I[1]]*gi[I[2],I[2]]*gi[I[3],I[3]]
if sys.argv[1]=='box':
    p=(sp.Rational(-2,7),sp.Rational(3,7),sp.Rational(6,7)); g,gi,G,Ric,S,C=geom([-1]+[t**(2*q) for q in p]); print('Kasner (-2/7,3/7,6/7) is vacuum:',all(x==0 for r in Ric for x in r))
    DC=cov(C,4,G); DDC=cov(DC,5,G); Bx={I:sum(gi[e,e]*DDC[(e,e)+I] for e in R) for I in C}
    CBC=sp.simplify(sum(up(C,I,gi)*Bx[I] for I in C if C[I]!=0)); I1=sp.simplify(sum(C[a,b,c,d]*C[c,d,e,f]*C[e,f,a,b]*gi[a,a]*gi[b,b]*gi[c,c]*gi[d,d]*gi[e,e]*gi[f,f] for a,b,c,d in C if C[a,b,c,d]!=0 for e in R for f in R)); Y=sp.simplify(sum(up(C,I,gi)*C[I] for I in C))
    print('C.Box C / (C_ab^cd C_cd^ef C_ef^ab) =',sp.simplify(CBC/I1)); BB=sp.simplify(sum(up(Bx,I,gi)*Bx[I] for I in C)); print('|Box C|^2 / (C.C)^2 =',sp.simplify(BB/Y**2))
if sys.argv[1]=='conf':                                            # rational identity in t; Box Y = g^tt Y'' + Y' (g^tt' + g^tt (ln|det g|)'/2)
    def I_1(d):
        g,gi,G,Ric,S,C=geom(d); Y=sp.cancel(sum(up(C,I,gi)*C[I] for I in C if C[I]!=0)); dt=g.det(); Y1=sp.cancel(sp.diff(Y,t)); box=gi[0,0]*sp.diff(Y1,t)+Y1*(sp.diff(gi[0,0],t)+gi[0,0]*sp.cancel(sp.diff(dt,t)/dt)/2)
        return [sp.cancel(x) for x in (Y**2*S-sp.Rational(3,2)*Y*box+sp.Rational(9,8)*gi[0,0]*Y1**2, Y**2*S-sp.Rational(3,2)*Y*box, Y)]
    om=1+t; base=[-1,1+t**2,1/(2+t)**2,1]; i0=I_1(base); i1=I_1([om**2*x for x in base])
    print('Om^10 I_1[Om^2 g] - I_1[g] = ',sp.cancel(i1[0]*om**10-i0[0]),' for all t ; I_1[g] = 0:',i0[0]==0,'; Om^4 Y[Om^2 g] = Y[g]:',sp.cancel(i1[2]*om**4-i0[2])==0,'; control without the 9/8 term covariant:',sp.cancel(i1[1]*om**10-i0[1])==0)
