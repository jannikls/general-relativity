"""Differentiate full 4D Kerr-Newman before contraction. Exact rational
Taylor arithmetic in (u,y,x) to degree two and (epsilon,amplitude) to (1,1).
"""
from flint import fmpq as Q
from itertools import product
from functools import lru_cache

O=(0,)*5
@lru_cache(None)
def mulkey(i,j):
    k=tuple(a+b for a,b in zip(i,j))
    if sum(k[:3])<=2 and max(k[3:])<=1:return k

class Jet(dict):
    def __init__(self,val=0):
        super().__init__(val if isinstance(val,dict) else {O:Q(val)} if val else {})
    def __add__(a,b):
        r=Jet(a)
        for k,v in Jet(b).items():
            r[k]=r.get(k,0)+v
            if not r[k]:del r[k]
        return r
    __radd__=__add__
    def __neg__(a):return Jet({k:-v for k,v in a.items()})
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,Jet):return Jet({k:v*b for k,v in a.items()}) if b else Jet()
        r=Jet()
        for i,v in a.items():
            for j,w in b.items():
                k=mulkey(i,j)
                if k is not None:r[k]=r.get(k,0)+v*w
        return Jet({k:v for k,v in r.items() if v})
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,Jet):return a*(Q(1)/b)
        q=1/b[O]
        t=1-b*q
        return a*(1+t*(1+t*(1+t*(1+t))))*q
    def __rtruediv__(a,b):return Jet(b)/a
    def diff(a,i):
        if i==3:return Jet()
        return Jet({tuple(j-(l==i) for l,j in enumerate(k)):v*k[i] for k,v in a.items() if k[i]})
    def center(a):return Jet({k:v for k,v in a.items() if not any(k[:3])})
    def coeff(a,i,j):return a.get((0,0,0,i,j),0)

def test(a,Y,X,n):
    u,dy,dx,e,h=[Jet({tuple(int(i==j) for j in range(5)):Q(1)}) for i in range(5)]
    y,x=dy+Y,dx+X
    r,rp=1+e*y,1+e
    P,p=y*y-1,1-x*x
    v=1+a*a
    S=r*r+a*a*x*x
    Sp=rp*rp+a*a*x*x
    # Delta=e^2 P. e^2 terms that survive corotation are retained in W.
    U2=(r*r+a*a)*(r*r+a*a)
    W=a*((r*r+a*a)*(y-1)*(r+rp)+e*P*Sp)/U2
    gphi=p*U2/S
    A=[(y-1)*(r*rp-a*a*x*x)/S,Jet(),Jet(),a*r*p/S]
    # H_n/H_n(point). The amplitude absorbs n^2.
    f=Y*Y-1
    logH=n*(u+dy/f-Y*dy*dy/(f*f))
    mode=h*S*(1+logH+logH*logH/2)
    B=-S*P*(rp*rp+a*a)*(rp*rp+a*a)/U2+mode
    C=mode/P
    D=S/P+mode/(P*P)
    det=B*D-C*C
    a0,d0,c0=D/det,B/det,-C/det
    Z=Jet()
    g=[[B+gphi*W*W,C,Z,gphi*W],[C,D,Z,Z],[Z,Z,S/p,Z],[gphi*W,Z,Z,gphi]]
    inv=[[a0,c0,Z,-W*a0],[c0,d0,Z,-W*c0],[Z,Z,p/S,Z],[-W*a0,-W*c0,Z,1/gphi+W*W*a0]]
    I=range(4)
    for i,j in product(I,repeat=2):assert not sum(g[i][k]*inv[k][j] for k in I)-(i==j)
    @lru_cache(None)
    def gam(k,i,j,g=g,inv=inv):
        return sum(inv[k][l]*(g[l][j].diff(i)+g[l][i].diff(j)-g[i][j].diff(l)) for l in I)/2
    @lru_cache(None)
    def at(k,i,j):return gam(k,i,j).center()
    F=[[ (A[j].diff(i)-A[i].diff(j)).center() for j in I] for i in I]
    inv=[[v.center() for v in row] for row in inv]
    g=[[v.center() for v in row] for row in g]
    stress=[[sum((1-a*a)*F[i][k]*inv[k][l]*F[j][l] for k,l in product(I,repeat=2)) for j in I] for i in I]
    F2=sum(inv[i][j]*stress[i][j] for i,j in product(I,repeat=2))
    E={}
    for i,j in product(I,repeat=2):
        ric=sum((gam(k,i,j).diff(k)-gam(k,k,i).diff(j)).center() for k in I)
        ric+=sum(at(k,k,l)*at(l,i,j)-at(k,j,l)*at(l,k,i) for k,l in product(I,repeat=2))
        E[i,j]=2*ric-4*stress[i][j]+g[i][j]*F2
        assert all(E[i,j].coeff(b,c)==0 for b,c in [(0,0),(0,1),(1,0)]),(a,i,j,E[i,j])
    # Opposite-frequency covector (-1,1/P,0,0) raised in the undeformed metric.
    G=1+a*a*X*X
    test=[1/f,1,0,-2*a*(Y-1)/(v*f)]
    overlap=sum(test[i]*test[j]*E[i,j].coeff(1,1) for i,j in product(I,repeat=2))
    ratio=overlap/(G*(2/f)**2)
    assert ratio==2*n/(v*G),(ratio,a,Y,X,n)

def thermal():
    points=[(Q(0),Q(3),Q(0),2),(Q(3,5),Q(7,4),Q(-1,3),3),
            (Q(1,2),Q(9,8),Q(2,7),7),(Q(1),Q(5),Q(1,2),2)]
    for p in points:test(*p)
    print('PASS exact 4D epsilon x TT variation at 4 points incl RN and Kerr, 2n/(R Gamma); no action factor included')
if __name__=='__main__':thermal()
