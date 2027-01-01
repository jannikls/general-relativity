"""Independent 4D Koszul construction. Ordered pairs in cyclic spatial order."""
from itertools import product, permutations

def curvature(v,w,x,reduce=lambda a:a):
    # At volume 1 in harmonic time. w is q'', not a proper-time derivative.
    I=range(4)
    sig=(-1,1,1,1)
    S=sum(v)
    def brackets(h,n):
        C=[[[0]*4 for _ in I] for _ in I]
        for i,j,k in [(1,2,3),(2,3,1),(3,1,2)]:
            C[i][0][i],C[i][i][0]=-h[i-1],h[i-1]
            C[i][j][k],C[i][k][j]=n[i-1],-n[i-1]
        return C
    def conn(C):
        return [[[reduce((C[a][b][c]-sig[a]*sig[b]*C[b][c][a]+sig[a]*sig[c]*C[c][a][b])*half)
                  for c in I] for b in I] for a in I]
    half=(v[0]*0+1)/2
    C=brackets(v,x)
    G=conn(C)
    T=conn(brackets([wi-S*vi for wi,vi in zip(w,v)],[(2*vi-S)*xi for vi,xi in zip(v,x)]))
    R={}
    for a,b,c,d in product(I,repeat=4):
        R[a,b,c,d]=reduce(sig[a]*((T[a][d][b] if c==0 else 0)-(T[a][c][b] if d==0 else 0)
          +sum(G[m][d][b]*G[a][c][m]-G[m][c][b]*G[a][d][m]-C[m][c][d]*G[a][m][b] for m in I)))
    ric={(b,d):reduce(sum(sig[a]*R[a,b,a,d] for a in I)) for b,d in product(I,repeat=2)}
    scal=reduce(sum(sig[a]*ric[a,a] for a in I))
    def g(a,b):
        return sig[a] if a==b else 0
    pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
    def weyl(a,b,c,d):
        return reduce(sig[c]*sig[d]*(R[a,b,c,d]-half*(
          g(a,c)*ric[b,d]-g(a,d)*ric[b,c]-g(b,c)*ric[a,d]+g(b,d)*ric[a,c])
          +(g(a,c)*g(b,d)-g(a,d)*g(b,c))*scal/6))
    W=[[weyl(a,b,c,d) for c,d in pairs] for a,b in pairs]
    L=range(6)
    W2=[[reduce(sum(W[a][c]*W[c][b] for c in L)) for b in L] for a in L]
    X=4*sum(W2[i][i] for i in L)
    Y=4*sum((1 if i<3 else -1)*W2[(i+3)%6][i] for i in L)
    J=8*sum(W2[i][j]*W[j][i] for i,j in product(L,repeat=2))
    return W, X,Y,J,scal

