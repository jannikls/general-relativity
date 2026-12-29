"""Short Taylor polynomials in real coordinates and reverse differentiation of
the original density. No gravitational field equation in this module."""
from itertools import product, permutations
from math import factorial
from mpmath import mp
mp.dps=175
m=mp.mpf
I=range(4)
eta=(-1,1,1,1)
def mat(f):return [[f(i,j) for j in I] for i in I]
def peak(seq):return max(map(abs,seq),default=m(0))
def fmt(x):return mp.nstr(x,9)
class J:
    # Multiindices are sorted words. Coefficients include factorial divisors.
    degree=2
    __slots__='d',
    def __init__(self,a):
        self.d=a if type(a)==dict else a.d if type(a)==J else {():m(a)}
    @property
    def val(self):return self.d.get((),m(0))
    def __getitem__(self,key):return self.d.get(key,m(0))
    def __add__(a,b):
        d=a.d.copy()
        for k,v in J(b).d.items():d[k]=d.get(k,0)+v
        return J(d)
    __radd__=__add__
    def __neg__(a):return J({k:-v for k,v in a.d.items()})
    def __sub__(a,b):return a+-J(b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        d={}
        if type(b)!=J:return J({k:v*b for k,v in a.d.items() if v and b})
        for i,v in a.d.items():
            if v:
                for j,u in b.d.items():
                    if u and len(i)+len(j)<=J.degree:
                        k=tuple(sorted(i+j)); d[k]=d.get(k,0)+v*u
        return J(d)
    __rmul__=__mul__
    def __truediv__(a,b):return a*(b**-1 if type(b)==J else 1/m(b))
    def __rtruediv__(a,b):return a**-1*b
    def series(a,cs):
        d=a-a.val
        res=J(0)
        for c in reversed(cs):res=res*d+c
        return res
    def __pow__(a,p):
        if isinstance(p,int) and p>=0:
            if p==0:return J(1)
            if p==1:return a
            b=a**(p//2)
            return b*b if p%2==0 else b*b*a
        x=a.val
        c=[x**p]
        for k in range(J.degree):c.append(c[-1]*(p-k)/(x*(k+1)))
        return a.series(c)
    def diff(a,i):
        return J({k[:k.index(i)]+k[k.index(i)+1:]:v*k.count(i) for k,v in a.d.items() if i in k})
    def integ(a,i):
        return J({tuple(sorted(k+(i,))):v/(1+k.count(i)) for k,v in a.d.items() if len(k)<J.degree})
    def trunc(a,n):return J({k:v for k,v in a.d.items() if len(k)<=n})
def var(x,i):return J({():m(x),(i,):m(1)})
def sqrt(x):return x**m('.5')
def exp(x):return x.series([mp.exp(x.val)/factorial(i) for i in range(J.degree+1)])
def log(x):return x.series([mp.log(x.val)]+[(-1)**(i-1)/(i*x.val**i) for i in range(1,J.degree+1)])
def asinh(x):return log(x+sqrt(1+x*x))
def cross(a,b):return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]
def frame(A,B,C,D,r,x=1,y=0):
    # n=(sqrt(1-Y^2-Z^2), Y,Z), parallel internal axes in the whole chart
    Y,Z=var(0,2),var(0,3)
    n=[sqrt(1-Y*Y-Z*Z),Y,Z]
    e=[[J(A),J(B),J(0),J(0)]]+[[z*C,z*D] for z in n]
    for dn in ([-Y/n[0],1,0],[-Z/n[0],0,1]):
        for row,d,w in zip(e[1:],dn,cross(n,dn)):row.append(r*(x*d+y*w))
    return e
def inverse(e):
    # Gauss-Jordan without permuting the actual coframe
    a=[row[:]+[int(i==j) for j in I] for i,row in enumerate(e)]
    det=1
    for i in I:
        if not abs(a[i][i].val):
            k=next(k for k in range(i+1,4) if a[k][i].val)
            a[i],a[k]=a[k],a[i];det=-det
        p=a[i][i];det=det*p
        a[i]=[x/p for x in a[i]]
        for k in I:
            if k!=i:a[k]=[x-a[k][i]*y for x,y in zip(a[k],a[i])]
    return det,[row[4:] for row in a]
class R:
    # Each node carries a spacetime jet. Adjoint derivatives are thus
    # differentiated in the actual four coordinates by the same tape.
    tape=[]
    __slots__='x','adj','edges'
    def __init__(self,x,*edges):
        self.x=J(x);self.adj=J(0);self.edges=edges;R.tape.append(self)
    @property
    def val(self):return self.x.val
    def __add__(a,b):return R(a.x+b.x,(a,1),(b,1)) if type(b)==R else R(a.x+b,(a,1))
    __radd__=__add__
    def __neg__(a):return R(-a.x,(a,-1))
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):return R(a.x*b.x,(a,b.x),(b,a.x)) if type(b)==R else R(a.x*b,(a,b))
    __rmul__=__mul__
    def reciprocal(a):
        q=a.x**-1
        return R(q,(a,-q*q))
    def __truediv__(a,b):return a*(b.reciprocal() if type(b)==R else 1/m(b))
    def __rtruediv__(a,b):return a.reciprocal()*b
def scalar(c):
    # c^a_bc antisymmetric in b,c. Formula works on numbers or AD nodes.
    return (sum(eta[b]*c[a,b,d]*(eta[a]*eta[d]*c[a,b,d]+2*c[d,b,a])
                for a,b,d in product(I,repeat=3))/4
            -sum(eta[d]*sum(c[a,a,d] for a in I)*sum(c[b,b,d] for b in I) for d in I))
def action(e,sign=-1):
    assert J.degree==2
    J.degree=1
    R.tape=[]
    a=mat(lambda i,j:R(e[i][j].trunc(1)))
    b=[mat(lambda i,j:R(e[i][j].diff(k))) for k in I]
    det,h=inverse(a)
    c={(i,j,k):sum(h[l][j]*h[o][k]*(b[l][i][o]-b[o][i][l]) for l,o in product(I,repeat=2))
       for i,j,k in product(I,repeat=3)}
    T=scalar(c)
    L=det*(T+sign*T*T/2000)
    L.adj=J(1)
    for node in reversed(R.tape):
        for parent,weight in node.edges:parent.adj=parent.adj+node.adj*weight
    residual=[a[i][j].adj.val-sum(b[k][i][j].adj[k,] for k in I) for i,j in product(I,repeat=2)]
    moment=[b[k][i][j].adj.val for k,i,j in product(I,repeat=3)]
    R.tape=[];J.degree=2
    return residual,T.x,moment,det.val
def spacetime(e):
    h=inverse(e)[1]
    return {(i,j,k):sum(h[i][a]*(e[a][k].diff(j)-e[a][j].diff(k)) for a in I)
            for i,j,k in product(I,repeat=3)}
def ricci2(e):
    g=mat(lambda i,j:sum(eta[a]*e[a][i]*e[a][j] for a in I))
    h=inverse(g)[1]
    G={(i,j,k):sum(h[i][a]*(g[a][k].diff(j)+g[j][a].diff(k)-g[j][k].diff(a)) for a in I)/2
       for i,j,k in product(I,repeat=3)}
    r=mat(lambda i,j:sum(G[k,i,j][k,]-G[k,i,k][j,]+
             sum(G[k,k,b].val*G[b,i,j].val-G[k,j,b].val*G[b,i,k].val for b in I) for k in I))
    mixed=mat(lambda i,j:sum(h[i][k].val*r[k][j] for k in I))
    return sum(mixed[i][j]*mixed[j][i] for i,j in product(I,repeat=2))
