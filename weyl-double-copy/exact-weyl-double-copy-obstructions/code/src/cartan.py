"""Generate class A curvature and Maxwell equations in exterior algebra.
The coefficients are functions represented by independent jets at the frame point."""
import sympy as s
import itertools as it
class Form(dict):
    def __init__(self,a=None):super().__init__({} if a is None else a)
    def __add__(self,g):return Form({k:self.get(k,0)+g.get(k,0) for k in set(self)|set(g)})
    def __neg__(self):return self.scale(-1)
    def __sub__(self,g):return self+-g
    def scale(self,c):return Form({k:c*v for k,v in self.items()})
    def __mul__(self,g):
        ans=Form()
        for a,b in it.product(self,g):
            if len(set(a+b))!=len(a+b):continue
            key=tuple(sorted(a+b))
            sign=(-1)**sum(i>j for i,j in it.product(a,b))
            ans[key]=ans.get(key,0)+sign*self[a]*g[b]
        return ans
    def zero(self):
        for k,v in self.items():assert s.expand(v)==0,(k,s.factor(v))
e=[Form({(i,):1}) for i in range(4)]
cyc=[(1,2,3),(2,3,1),(3,1,2)]
N=[0]+list(s.symbols('N1:4')); k=[0]+list(s.symbols('p v w'))
dk=[0]+list(s.symbols('dp dv dw'))
H=[k[i]-N[i]+sum(N)/2 for i in range(4)]
w=[[Form() for _ in e] for _ in e]; de=[Form() for _ in e]
D={k[i]:dk[i] for i,j,l in cyc}
for i,j,l in cyc:
    de[i]=(e[0]*e[i]).scale(H[i])+(e[j]*e[l]).scale(N[i])
    w[i][0]=e[i].scale(H[i]);w[0][i]=-w[i][0]
    w[j][l]=e[i].scale(H[i]-k[i]);w[l][j]=-w[j][l]
    D[N[i]]=N[i]*(H[i]-H[j]-H[l])
def d(g):
    r=Form()
    for (i,),f in g.items():
        t=sum(s.diff(f,a)*b for a,b in D.items())
        r=r+de[i].scale(f)+(e[0]*e[i]).scale(t)
    return r
def add(gs):return sum(gs,Form())
def O(i,j):return d(w[i][j])+add(w[i][u]*w[u][j] for u in range(4))
for a in range(4):
    (de[a]+add(w[a][b]*e[b] for b in range(4))).zero()
for i,j,l in cyc:
    C=O(i,0)-O(j,l)
    target=(e[0]*e[i]).scale(dk[i]+H[i]*k[i])+(e[j]*e[l]).scale(k[i]*N[i]+k[j]*k[l])
    (C-target).zero()
print('all four torsions and three chiral curvature forms verified')
u,x,y,z,K,dK=s.symbols('u x y z K dK')
dlog=add(b.scale(a) for a,b in zip([u,x,y,z],e))
dF=Form()
for i,j,l in cyc:
    B=e[0]*e[i]+e[j]*e[l]
    dB=de[0]*e[i]-e[0]*de[i]+de[j]*e[l]-e[j]*de[l]
    f=[0,0,1,K][i]
    dF=dF+(dlog*B+dB).scale(f)
    if i==3:dF=dF+(e[0]*B).scale(dK)
print('dF / f', {k:s.expand(v) for k,v in dF.items()})
target=(e[1]*e[2]*e[3]).scale(y+K*z)+(e[0]*e[2]*e[3]).scale(z-K*y)+(e[0]*e[3]*e[1]).scale(u+k[1]+k[3]+K*x)+(e[0]*e[1]*e[2]).scale(K*(u+k[1]+k[2])+dK-x)
(dF-target).zero()
print('four Maxwell components verified')
# scalar operator, x=cos(theta)
r,x,a,M=s.symbols('r x a M')
for sign in [1,-1]:
    S=1/(r+sign*s.I*a*x)
    box=(s.diff((r*r-2*M*r+a*a)*S.diff(r),r)+s.diff((1-x*x)*S.diff(x),x))/(r*r+a*a*x*x)
    assert s.cancel(box+2*M*S**4)==0
print('Kerr strict scalar checked both signs')
