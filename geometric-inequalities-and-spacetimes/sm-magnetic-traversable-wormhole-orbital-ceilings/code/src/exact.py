"""Small exact checks. Python stdlib only. Laurent terms in r and m=2GM."""
from fractions import Fraction as F
from math import log2
import sys
def degeneracy(q):
    # Units of one sixth of a Chern number
    w=3*(q%2); c=2*((q+1)%3-1)
    cvec=[c,c,-2*c]; wvec=[w,-w]
    Q=[[q+t+j for j in cvec] for t in wvec]
    L=[-3*q+t for t in wvec]; U=[-4*q-j for j in cvec]; D=[2*q-j for j in cvec]
    v=Q[0]+Q[1]+L+U+D+[6*q]
    def pos(t):
        assert not any(i%6 for i in t) and sum(t)==0
        return sum(abs(i) for i in t)//4 # 3 generations, 2 chiralities, 6 units
    def su(n,k):return F((n*n-1)*k,k+n)
    free,lep=pos(v),pos(L+[6*q])
    assert free==(12 if q==1 else 9*q) and lep==3*q
    assert max([abs(i-j) for i in cvec for j in cvec]+[2*w])<=6
    weak=1 if w else su(2,pos(Q[0]+L[:1]))
    k=pos([x[0] for x in Q+[U,D]])
    color=1+su(2,k) if c else su(3,k)
    ir=free-1-weak-color
    assert 0<ir<free and free-ir<12
    if q%6==0:assert ir==9*q-1-su(2,3*q//2)-su(3,2*q)
    if q==6:assert ir==54-1-F(27,11)-F(32,5)
    return [q,free,lep,ir,int(ir/8+F(1,2))]
def counts(c):
    # If F(x)=prod_{odd j}(1+x^j)^(4c), expand x F'/F and recover every coefficient.
    m=c//8
    a=[0]*(m+1);p=[1]
    for j in range(1,m+1,2):
        for k in range(1,m//j+1):a[j*k]+=4*c*j*(-1)**(k-1)
    for k in range(1,m+1):
        z=sum(p[k-i]*a[i] for i in range(1,k+1))
        assert z%k==0;p.append(z//k)
    return sum(p)
class Poly(dict):
    def __init__(self,x):
        if not isinstance(x,dict):x={(0,0):x}
        super().__init__((k,F(v)) for k,v in x.items() if v)
    def __add__(self,x):
        y=self.copy()
        for k,v in Poly(x).items():y[k]=y.get(k,0)+v
        return Poly(y)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return (-self)+x
    def __mul__(self,x):
        y={}
        for (a,b),c in self.items():
            for (i,j),v in Poly(x).items():
                k=(a+i,b+j);y[k]=y.get(k,0)+c*v
        return Poly(y)
    __rmul__=__mul__
    def diff(self):return Poly({(i-1,j):i*c for (i,j),c in self.items()})
    def primitive(self):return Poly({(i+1,j):c/(i+1) for (i,j),c in self.items()})
    def horizon(self):
        ans=Poly(0)
        for (i,j),c in self.items():
            term=c*R(i)
            for _ in range(j):term=term*(R(1)+R(-1))
            ans=ans+term
        return ans
    def at1(self,n=0):
        p=self
        for _ in range(n):p=p.diff()
        assert all(j==0 for (i,j) in p)
        return sum(p.values())
    def __str__(self):
        return ' '.join(f'({a})r^{i}m^{j}' for (i,j),a in sorted(self.items())) or '0'
def R(n):return Poly({(n,0):1})
def response(a,b):
    # RN in units of unperturbed extremal radius, kappa^2=1. m is held fixed in radial variations.
    m=Poly({(0,1):1});f=1-m*R(-1)+R(-2)
    fp=f.diff()
    def EL(A,B,C):return A-B.diff()+C.diff().diff()
    H=F(8,3)*b*R(-2)
    U=EL(16*a*R(-6)+H*(-F(1,2)*fp.diff()+fp*R(-1)+(1-f)*R(-2)),
           H*(-F(3,2)*fp+f*R(-1)),-H*f)
    V=EL(-H*R(-2),H*R(-1),-F(1,2)*H)
    h=R(-1)*U.primitive();n=(-V*R(-1)).primitive()
    assert not (U-(R(1)*h).diff()) and not (V+R(1)*n.diff())
    # mH = r + 1/r + dm. Temperature variable tau = 4 pi T.
    dm=R(1)*h.horizon();tau0=fp.horizon()
    dt=h.diff().horizon()+dm*R(-2)+tau0*n
    dr=-dt.at1()/tau0.at1(1)
    assert dm.at1(1)+2*dr==0
    dM=dm.at1()/2
    dS=2*dr+F(8,3)*b
    dC=(dm.at1(2)-6*dr)/2-2*(dt.at1(1)+dr*tau0.at1(2))/tau0.at1(1)
    # Independent free energy. Integrate the perturbation from rh to infinity.
    lag0=16*a*R(-6)+H*(-F(1,2)*fp.diff()+fp*R(-1)+(1-f)*R(-2))
    df=lag0.primitive().horizon()
    # F/(4pi) = m_ext - S0*tau/(16pi^2) - C*tau^2/(32pi)
    # r=1+tau/2+5*tau^2/8, S0=8pi^2 and C=8pi in these units.
    assert (dM,dS,dC)==(df.at1()/2,-df.at1(1),-(5*df.at1(1)+df.at1(2))/2)
    assert dM==-F(2,5)*(4*a+b) and dS==-16*a and dC==2*(4*a-3*b)
    print('a b',a,b,'h',h,'n',n,'dr',dr,'fractional M S C',dM,dS,dC)
if __name__=='__main__':
    response(1,0);response(0,1);response(1,4);response(1,-4)
    for c in [54,540,2700]: print('NS count',c,log2(counts(c))/c)
    print('q c lepton cIR floor(A+1/2)')
    for q in range(1,601):print(*degeneracy(q))
