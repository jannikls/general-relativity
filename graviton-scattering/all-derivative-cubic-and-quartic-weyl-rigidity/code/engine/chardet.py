if not __debug__: raise SystemExit(90)
# Exact characteristic determinants over Q of  R + c3 C^3 + ct3 *C C C + (Ricci-dependent cubic terms), linearised on a vacuum background and frozen at a point.
# h in 10 components; gauge removed by dropping h_0a (rows and columns).  E(xi) = E2 + eps*E4 (order 4, Weyl tensor D) or E2 + eps*V3 (order 3, gradient of D).  Momentum convention for E4, derivative convention for V3.
import random,sys; from itertools import permutations; from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as FM
R=range(4); eta=[-1,1,1,1]; BV=[(a,b) for a in R for b in R if a<b]; HB=[(a,b) for a in R for b in R if a<=b]; RED=[i for i,(a,b) in enumerate(HB) if a>0]
rq=lambda n=5:Q(random.randint(-n,n),random.randint(1,3))
def eps(p):
    s=1
    for i in range(len(p)):
        for j in range(i): s*=(p[i]>p[j])-(p[i]<p[j])
    return s
def weyl_from_EB(E,B):                                             # C_0i0j=E_ij, C_0ijk=-eps_jkl B_il, C_ijkl=-eps_ijm eps_kln E_mn
    C=[[[[Q(0)]*4 for _ in R] for _ in R] for _ in R]; e=lambda i,j,k:eps((i,j,k))
    for i in range(3):
        for j in range(3):
            v=E[i][j]; C[0][i+1][0][j+1]+=v; C[i+1][0][j+1][0]+=v; C[0][i+1][j+1][0]-=v; C[i+1][0][0][j+1]-=v
            for k in range(3):
                w=-sum((e(j,k,l)*B[i][l] for l in range(3)),Q(0)); C[0][i+1][j+1][k+1]+=w; C[i+1][0][j+1][k+1]-=w; C[j+1][k+1][0][i+1]+=w; C[j+1][k+1][i+1][0]-=w
                for l in range(3): C[i+1][j+1][k+1][l+1]-=sum((e(i,j,m)*e(k,l,n)*E[m][n] for m in range(3) for n in range(3)),Q(0))
    return C
def chkW(C):
    ok=all(C[a][b][c][d]==C[c][d][a][b]==-C[b][a][c][d] and C[a][b][c][d]+C[a][c][d][b]+C[a][d][b][c]==0 for a in R for b in R for c in R for d in R)
    return ok and all(sum(eta[a]*C[a][b][a][d] for a in R)==0 for b in R for d in R)
def star(C): return [[[[sum((Q(1,2)*eps((a,b,e,f))*eta[e]*eta[f]*C[e][f][c][d] for e in R for f in R if len({a,b,e,f})==4),Q(0)) for d in R] for c in R] for b in R] for a in R]
def lin(*t): return [[[[sum((x*C[a][b][c][d] for x,C in t),Q(0)) for d in R] for c in R] for b in R] for a in R]
def rtf():
    M=[[rq() for _ in range(3)] for _ in range(3)]; M=[[(M[i][j]+M[j][i])/2 for j in range(3)] for i in range(3)]; t=sum(M[i][i] for i in range(3))/3
    return [[M[i][j]-(t if i==j else 0) for j in range(3)] for i in range(3)]
mix=lambda C:[[C[a][b][c][d]*eta[a]*eta[b] for (c,d) in BV] for (a,b) in BV]                     # C^{ab}_{cd} on a<b
def curv(k1,k2,i):                                                 # linearised Riemann, Ricci of basis element i with derivatives k1,k2 (symmetrised)
    a0,b0=HB[i]; h=[[Q(int((a,b) in ((a0,b0),(b0,a0)))) for b in R] for a in R]; kk=[[(k1[a]*k2[b]+k1[b]*k2[a])/2 for b in R] for a in R]
    Rm=[[[[(kk[b][c]*h[a][d]+kk[a][d]*h[b][c]-kk[a][c]*h[b][d]-kk[b][d]*h[a][c])/2 for d in R] for c in R] for b in R] for a in R]
    Ric=[[sum(eta[a]*Rm[a][b][a][d] for a in R) for d in R] for b in R]; r=sum(eta[a]*Ric[a][a] for a in R); g=lambda a,b:eta[a] if a==b else 0
    W=[[[[Rm[a][b][c][d]-(g(a,c)*Ric[b][d]-g(a,d)*Ric[b][c]-g(b,c)*Ric[a][d]+g(b,d)*Ric[a][c])/2+r*(g(a,c)*g(b,d)-g(a,d)*g(b,c))/6 for d in R] for c in R] for b in R] for a in R]
    S=[[Ric[a][b]-(r/4*eta[a] if a==b else 0) for b in R] for a in R]
    return mix(W),S,r,Ric
def matprod(A,B): BT=list(zip(*B)); return [[sum((x*y for x,y in zip(r,c) if x and y),Q(0)) for c in BT] for r in A]
def form(D,L,Rt,co):                                               # bilinear form; co=(cubic Weyl, S S D, r C.D);  D already contains c3, ct3
    DM=mix(D); n=len(L); X=[[Q(0)]*n for _ in range(n)]
    if co[0]:
        DR=[matprod(DM,x[0]) for x in Rt]; RD=[matprod(x[0],DM) for x in Rt]
        for i in range(n):
            for j in range(n): Mi=L[i][0]; X[i][j]+=co[0]*12*sum((Mi[p][q]*(DR[j][q][p]+RD[j][q][p]) for p in range(6) for q in range(6) if Mi[p][q]),Q(0))
    for i in range(n):
        for j in range(n):
            Si,Sj=L[i][1],Rt[j][1]
            if co[1]: X[i][j]+=co[1]*sum((D[a][b][c][d]*eta[a]*eta[b]*eta[c]*eta[d]*Si[a][c]*Sj[b][d] for a in R for b in R for c in R for d in R if D[a][b][c][d]),Q(0))
            if co[2]: X[i][j]+=co[2]*4*(L[i][2]*sum((DM[p][q]*Rt[j][0][q][p] for p in range(6) for q in range(6)),Q(0))+Rt[j][2]*sum((DM[p][q]*L[i][0][q][p] for p in range(6) for q in range(6)),Q(0)))
    return X
def E2(xi,sgn):                                                    # quadratic form of sqrt(g) R: sgn*(1/2) h.G(h)
    X=[]; cs=[curv(xi,xi,i) for i in range(10)]
    for i,(a,b) in enumerate(HB):
        X.append([sgn*Q(1,2)*(1 if a==b else 2)*eta[a]*eta[b]*(cs[j][3][a][b]-(eta[a]*cs[j][2]/2 if a==b else 0)) for j in range(10)])
    return X,cs
def det_eps(A,B,keep=RED):                                         # det(A+eps B) as polynomial in eps, by exact interpolation
    n=len(keep); xs=list(range(n+1)); ys=[FM(n,n,[A[i][j]+x*B[i][j] for i in keep for j in keep]).det() for x in xs]; r=P([0])
    for i,x in enumerate(xs):
        t=P([1])
        for z in xs:
            if z!=x: t=t*P([Q(-z,x-z),Q(1,x-z)])
        r+=t*ys[i]
    return r
def e23(D,xi):                                                     # A_ab = D_acbd xi^c xi^d ; e2=-tr A^2/2, e3=tr A^3/3
    up=[eta[a]*xi[a] for a in R]; A=[[sum((D[a][c][b][d]*up[c]*up[d] for c in R for d in R),Q(0))*eta[a] for b in R] for a in R]; A2=matprod(A,A); A3=matprod(A2,A)
    return -sum(A2[a][a] for a in R)/2, sum(A3[a][a] for a in R)/3
sq=lambda x:sum(eta[a]*x[a]*x[a] for a in R)
def nullw(kind):                                                   # type N Weyl tensors: kind=(direction sign, polarisation angle as rational point), wave along +-z
    s,(p,q)=kind; E=[[Q(p),Q(q),Q(0)],[Q(q),Q(-p),Q(0)],[Q(0)]*3]; J=[[Q(0),Q(-1),Q(0)],[Q(1),Q(0),Q(0)],[Q(0)]*3]; B=matprod(J,E); return weyl_from_EB(E,[[s*x for x in r] for r in B])
