"""Interval certificates using Arb, including differentiation on real parameter balls."""
if not __debug__: raise RuntimeError("Run without -O")
from precise import acb, arb, ctx
from flint import arb_mat
from kerr_3freq import orbit
from hunt_triple import SPIN,TARGET
import csv

class Jet:
    """Nested forward differentiation. Layers are independent copies of (p,e,x)."""
    def __init__(self,v,d):
        self.v,self.d=v,d
    def __neg__(self):return Jet(-self.v,[-x for x in self.d])
    def __add__(self,b):
        if isinstance(b,Jet):return Jet(self.v+b.v,[x+y for x,y in zip(self.d,b.d)])
        return Jet(self.v+b,self.d)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        if isinstance(b,Jet):return Jet(self.v*b.v,[x*b.v+self.v*y for x,y in zip(self.d,b.d)])
        return Jet(self.v*b,[x*b for x in self.d])
    __rmul__=__mul__
    def inv(self):
        v=1/self.v
        return Jet(v,[-v*v*x for x in self.d])
    def __truediv__(self,b):return self*b.inv() if isinstance(b,Jet) else self*(arb(1)/b)
    def __rtruediv__(self,b):return self.inv()*b
    def __pow__(self,n):
        assert n==2
        return self*self

def sqrt(x):
    if not isinstance(x,Jet):return x.sqrt()
    s=sqrt(x.v)
    return Jet(s,[t/(2*s) for t in x.d])

def elliptic(f,*xs):
    assert all(0<x<1 for x in xs)
    y=f(*map(acb,xs))
    assert y.imag.contains(0) and y.real.is_finite()
    return y.real

def K(x):
    if not isinstance(x,Jet):return elliptic(acb.elliptic_k,x)
    m=x.v
    k=K(m)
    dk=(Et(m)/(1-m)-k)/(2*m)
    return Jet(k,[dk*t for t in x.d])

def Et(x):
    if not isinstance(x,Jet):return elliptic(acb.elliptic_e,x)
    m=x.v
    e=Et(m)
    de=(e-K(m))/(2*m)
    return Jet(e,[de*t for t in x.d])

def Pi(x,y):
    if not isinstance(x,Jet):return elliptic(acb.elliptic_pi,x,y)
    n,m=x.v,y.v
    p=Pi(n,m)
    e=Et(m)
    dn=(n*e+(m-n)*K(m)+(n*n-m)*p)/(2*(m-n)*(n-1)*n)
    dm=(p-e/(1-m))/(2*(n-m))
    return Jet(p,[dn*s+dm*t for s,t in zip(x.d,y.d)])

def jets(a,y,depth=1):
    for _ in range(depth):
        y=[Jet(v,[arb(int(i==j)) for j in range(3)]) for i,v in enumerate(y)]
    return orbit(a,*y,(sqrt,arb.pi(),K,Pi,Et))

def col(v):return arb_mat([[x] for x in v])
def jacobian(v):return arb_mat([x.d for x in v])
def values(v):return col([x.v for x in v])

def contract(f0,J0,J,radius):
    n=J.nrows()
    Y=J0.inv()
    M=arb_mat([[arb(int(i==j)) for j in range(n)] for i in range(n)])-Y*J
    d=Y*f0
    q=max(sum(abs(M[i,j]).upper() for j in range(n)) for i in range(n))
    err=max(abs(d[i,0]).upper() for i in range(n))
    print("radius, q, correction",radius.str(8),q.str(12),err.str(12))
    assert q<arb('0.5') and err<radius.lower()/4
    return q,err

def check():
    ctx.dps=230
    a=arb(SPIN)
    target=col(list(map(arb,TARGET)))
    rad=arb('1e-100')
    with open('orbits.csv') as f: rows=list(csv.DictReader(f))
    assert len(rows)==4
    last=last_ur=arb(0)
    with open('certificate.csv','w') as f:
        wr=csv.writer(f)
        wr.writerow('e E L Q rp_minus_r3 Jpex J3 Jmino_ELQ q_bound correction_bound inverse_inf_bound p x Gamma detH'.split())
        for i,row in enumerate(rows):
            y=[arb(row[k]) for k in ('p','e','x')]
            b=[v+arb(0,rad) for v in y]
            assert b[0]>0 and 0<b[1]<1 and 0<b[2]<1
            o0=jets(a,y)[0]
            o,u,t,c,r=jets(a,b)
            E,L,Q=[v.v for v in c]
            A,B,C,D=[v.v for v in r]
            assert last<E<1 and L>0 and Q>0 and A>B>C>1+sqrt(1-a*a)>1>D>0
            assert E*(B*B+a*a)-a*L>0 and t.v>0
            last=E
            assert u[0].v>last_ur
            last_ur=u[0].v
            J=jacobian(o)
            H=jacobian(c)
            q,err=contract(values(o0)-target,jacobian(o0),J,rad)
            assert q<arb('1e-59') and err<arb('1e-150')
            # Cover a full cube of targets, including incommensurate triples.
            Y=jacobian(o0).inv()
            norm=max(sum(abs(Y[i,j]).upper() for j in range(3)) for i in range(3))
            assert err+norm*arb('1e-108')<rad.lower()/4
            assert not H.det().contains(0)
            j=J.det()
            j3=j/H.det()
            ju=jacobian(u).det()/H.det()
            assert j*(-1)**i>0 and not j3.contains(0) and not ju.contains(0)
            for k,v in zip('E L Q ra rp r3 r4 Ur Ut Up Gamma Or Ot Op Jpex'.split(),
                           [z.v for z in (*c,*r,*u,t,*o)]+[j]):
                assert v.overlaps(arb(row[k])),k
            assert all(v.v.rel_accuracy_bits()>=180 for v in (*c,*u,*o,t,*r))
            wr.writerow([v.str(65) for v in (b[1],E,L,Q,B-C,j,j3,ju,q,err,norm,b[0],b[2],t.v,H.det())])
            print("J3, Jmino",j3.str(10),ju.str(10))
if __name__=='__main__':check()
