"""Polynomial verification in an unrestricted orthonormal frame. Work over
QQ[F_6,W_10,(nabla F)_16]. No special orientation of F or Weyl basis.
"""
import numpy as np
from itertools import combinations,combinations_with_replacement,product
from sympy import Matrix, QQ
from sympy.polys.rings import ring

r4=range(4)
skew=list(combinations(r4,2))
sym=list(combinations_with_replacement(r4,2))
def nullspace(basis,constraints,variables):
    ker=Matrix([constraints(t) for t in basis]).T.nullspace()
    assert len(ker)==len(variables)
    out=np.zeros_like(basis[0],dtype=object)
    for v,z in zip(ker,variables):
        for a,t in zip(v,basis):
            if a:
                assert a.is_Integer
                out+=t*(int(a)*z)
    return out

def heat():
    R,*gens=ring('u:32',QQ)
    half=R.one/2
    eye=np.eye(4,dtype=int).astype(object)
    def unit(i,j):
        return np.outer(eye[i],eye[j])
    two=[unit(i,j)-unit(j,i) for i,j in skew]
    F=sum(t*v for t,v in zip(two,gens[:6]))
    def outer(a,b):return np.multiply.outer(a,b)
    def ric(T):return sum(T[i,:,i,:] for i in r4)
    def wc(T):
        a=ric(T)
        return [a[i,j] for i,j in sym]+[T[0,1,2,3]+T[0,2,3,1]+T[0,3,1,2]]
    W=nullspace([outer(a,b)+outer(b,a) for a,b in combinations_with_replacement(two,2)],wc,gens[6:16])
    def maxwell(T):
        return [sum(T[i,i,j] for i in r4) for j in r4]+[T[i,j,k]+T[j,k,i]+T[k,i,j] for i,j,k in combinations(r4,3)]
    dF=nullspace([outer(a,b) for a,b in product(eye,two)],maxwell,gens[16:])
    def dot(a,b):return (a*b).sum()
    def trace(a):return sum(a.diagonal())
    def van(a):return not any(a.flat)
    F2=dot(F,F)
    S=2*(F@F.T)-eye*(half*F2)
    T=outer(eye,S)+outer(S,eye)
    T=W+(T.transpose(0,2,1,3)-T.transpose(0,2,3,1))*half
    assert van(ric(T)-S) and not trace(S) and not any(maxwell(dF))
    K,J,N=dot(T,T),dot(S,S),dot(dF,dF)
    U=dot(T,outer(F,F))
    BF=N-U+J
    # Differentiate the metric inverse, sqrt(g), and the two F insertions separately.
    def vary(h,f):
        k=F@F.T
        dk=f@F.T+F@f.T-F@h@F.T
        dscalar=trace(dk)-trace(h@k)
        return 2*dk-(h*F2+eye*dscalar)*half
    def density(h,X):
        return X*(half*trace(h))-h@X-X@h
    def lich(h):
        c=np.array([[dot(T[i,:,j,:],h) for j in r4] for i in r4],dtype=object)
        return S@h+h@S-2*c
    Z=np.zeros((4,4),dtype=object)
    hb=[unit(i,j) if i==j else unit(i,j)+unit(j,i) for i,j in sym]
    def pack(h,b):return [h[i,j] for i,j in sym]+list(b)
    def cols(hs,bs):return np.array(hs+bs,dtype=object).T
    def cross(k,X):
        return cols([pack(Z,-density(h,X)[k]) for h in hb],
                    [pack(-2*vary(Z,np.outer(eye[k],b)-np.outer(b,eye[k])),Z[0]) for b in eye] if X is F else
                    [pack(-4*(f@X.T+X@f.T)+eye*(2*dot(f,X)),Z[0]) for b in eye for f in [np.outer(eye[k],b)-np.outer(b,eye[k])]])
    P=[cross(k,F) for k in r4]
    DP=[[cross(k,X) for k in r4] for X in dF]
    div=sum(DP[i][i] for i in r4)
    Q=cols([pack(lich(h)-2*vary(h,Z),-sum(density(h,dF[k])[k] for k in r4)) for h in hb],
           [pack(Z,S@b) for b in eye])
    G=cols([pack((h-eye*(half*trace(h)))*np.array([[1 if i==j else 2 for j in r4] for i in r4]),Z[0]) for h in hb],
           [pack(Z,8*b) for b in eye])
    assert all(van(G@p+p.T@G) for p in P) and van(G@(Q-div)-Q.T@G)
    assert not van(P[0]+P[0].T)
    # Lie derivative of a two-form and of its density dual, all first jets.
    for i,j in product(r4,repeat=2):
        A=unit(i,j)
        h=A+A.T
        f=A@F+F@A.T
        assert van(vary(h,f)-A@S-S@A.T)
        assert van(f+density(h,F)-F*trace(A)+A.T@F+F@A)
    E=-Q+div*half-sum(p@p for p in P)*(half**2)
    def tr2(A):return dot(A,A.T)
    curv=ghost=0
    for i,j in skew:
        M=T[:,:,i,j]
        C=cols([pack(M@h+h@M.T,Z[0]) for h in hb],[pack(Z,M@b) for b in eye])
        O=C-(DP[i][j]-DP[j][i])*half+(P[i]@P[j]-P[j]@P[i])*(half**2)
        curv+=2*tr2(O)
        ghost+=2*tr2(M)
    assert ghost==-K and tr2(S)==J
    a,b=tr2(E)-2*J,curv-2*ghost
    assert trace(E)-2*trace(S)==6*F2
    assert a==3*K-9*J+3*U+9*F2**2+3*BF
    assert b==-5*K+56*J-18*U-54*F2**2-18*BF
    scalar=2*(K-J)
    def weight(g):return (14-g*5)*scalar+180*(tr2(E)-g*J)+30*(curv-g*ghost)
    assert weight(2)==398*K+52*J and 2*scalar+180*J+30*ghost==-26*K+176*J
    assert weight(1)!=weight(2) and weight(0)!=weight(2)
    assert not van(Q-Q.T) and tr2(-Q)!=tr2(E)
    print('PASS 32 indeterminates, 6 F + 10 Weyl + 16 dF. All 14 columns, 16 Ward jets, formal adjoints')
    print('PASS str E=6F^2; E^2 and Omega^2 (including divergence), scalar (2,-2), Maxwell (-26,176), EM (398,52) + 360 box F^2')
    print('REJECT identity field metric, omitted connection, single or missing FP weight')
if __name__=='__main__':heat()
