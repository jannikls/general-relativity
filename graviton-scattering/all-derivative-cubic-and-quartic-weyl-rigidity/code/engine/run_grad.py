if not __debug__: raise SystemExit(90)
# After the Ricci completion that kills the order-4 symbol, C^3 acts through the gradient of the Weyl tensor.  Zoom at a point with C=0, grad C != 0.
from chardet import *; random.seed(int(sys.argv[1])); TUNED=(1,Q(-6),Q(1,2)); Z=[Q(0)]*4
def wave(kind,prof):                                               # cubic profile: C(x)=X*N+Y*(+-)starN, (X,Y) transverse coordinates rotated by a rational angle; returns [d_c C]
    N=nullw(kind); S=star(N); p,q=prof
    for sg in (1,-1):
        G=[lin((0,N)),lin((p,N),(q,S)),lin((-sg*q,N),(sg*p,S)),lin((0,N))]
        if bianchi(G): return G
    assert 0
def bianchi(G): return all(G[e][a][b][c][d]+G[a][b][e][c][d]+G[b][e][a][c][d]==0 for e in R for a in R for b in R for (c,d) in BV) and all(sum(eta[a]*G[a][a][b][c][d] for a in R)==0 for b in R for (c,d) in BV)
def boost(G,L):                                                    # L^a_b rational Lorentz matrix acting on all indices
    T=[[[[[G[e][a][b][c][d] for d in R] for c in R] for b in R] for a in R] for e in R]
    def tr(T,ax):
        import itertools; O={}
        for I in itertools.product(R,repeat=5):
            v=T[I[0]][I[1]][I[2]][I[3]][I[4]]
            if v:
                for n in R:
                    if L[I[ax]][n]: J=I[:ax]+(n,)+I[ax+1:]; O[J]=O.get(J,Q(0))+v*L[I[ax]][n]
        return [[[[[O.get((e,a,b,c,d),Q(0)) for d in R] for c in R] for b in R] for a in R] for e in R]
    for ax in range(5): T=tr(T,ax)
    return T
rotx=lambda c,s:[[Q(1),0,0,0],[0,Q(1),0,0],[0,0,c,s],[0,0,-s,c]]; rotx_=lambda c,s:[[Q(x) for x in r] for r in rotx(c,s)]
addG=lambda *g:[lin(*[(1,x[e]) for x in g]) for e in R]
def V3(G,xi,co=TUNED):
    cs=[curv(xi,xi,i) for i in range(10)]; X=[[Q(0)]*10 for _ in range(10)]
    for c in R:
        if not any(G[c][a][b][m][n] for a in R for b in R for m in R for n in R): continue
        e=[Q(int(a==c)) for a in R]; L=[]
        for i in range(10): w,s,r,_=curv(xi,e,i); L.append(([[2*y for y in z] for z in w],[[2*y for y in z] for z in s],2*r))
        # index position: d_c acts with lower index, matched with d/dxi_c, so no metric factor
        F=form(G[c],L,cs,co)
        for i in range(10):
            for j in range(10): X[i][j]+=F[i][j]
    return X
def go(name,G,c3,ct,n=3):
    G=[lin((c3,g),(ct,star(g))) for g in G]; dg=set(); anti=True; out=[]
    for _ in range(n):
        xi=[rq(6)+Q(1,7) for _ in R]; A,_=E2(xi,-1); V=V3(G,xi); anti&=all(V[i][j]==-V[j][i] for i in range(10) for j in range(10)); d=det_eps(A,V); dg.add(d.degree()); out.append(d[2]/d[0]*sq(xi)**2)
    m=max(dg); print(f'{name:52s} V3 antisymmetric: {anti}; deg_eps={sorted(dg)}; deg det E_rr={12+m}; data D={4+m}',flush=True)
if __name__=='__main__':
    c3,ct=rq()+Q(1,5),rq()+Q(1,9)
    W1=wave((1,(1,0)),(Q(1),Q(0))); go('one pp-wave zeta^3, c3 only',W1,1,0); go('one pp-wave zeta^3, ct3 only',W1,0,1); go('one pp-wave zeta^3, both',W1,c3,ct)
    W2=wave((-1,(1,0)),(Q(3),Q(1))); go('two opposite pp-waves, both',addG(W1,W2),c3,ct)
    W3=boost(wave((1,(1,0)),(Q(1),Q(2))),rotx_(Q(3,5),Q(4,5))); assert bianchi(W3); go('three pp-waves, both',addG(W1,W2,W3),c3,ct)
    # several waves: N6 along lines through the light cone
    G=[lin((c3,g),(ct,star(g))) for g in addG(W1,W2,W3)]; n0=[Q(5),Q(3),Q(4),Q(0)]; assert sq(n0)==0; w=[Q(1),Q(2),Q(0),Q(-1)]; xs=[Q(k) for k in range(1,9)]; ys=[]
    for x in xs: xi=[a+x*b for a,b in zip(n0,w)]; A,_=E2(xi,-1); d=det_eps(A,V3(G,xi)); ys.append(d[2]/d[0]*sq(xi)**2)
    p=P([0])
    for x,y in zip(xs,ys):
        t=P([y])
        for z in xs:
            if z!=x: t=t*P([-z/(x-z),1/(x-z)])
        p+=t
    print('three waves: N6 along a line has degree',p.degree(),'(8 nodes); value on the light cone:',p[0],'; identically zero:',p==0)
