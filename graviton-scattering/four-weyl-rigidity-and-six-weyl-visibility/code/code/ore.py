"""Fresh differential-operator implementation. The rational quaternion scalar
class Q and q constructor are shared with the companion quaternion examples."""
if not __debug__:
    raise SystemExit("disabled assertions: remove -O, -OO or PYTHONOPTIMIZE")
from flint import fmpq_poly as FP
from random import Random
class Q:                                                        # (a+bi+cj+dk)/den, common denominator
    __slots__='v','d'
    def __init__(s,v,d=None):
        v=[c if isinstance(c,FP) else FP(c) for c in v]; d=FP([1]) if d is None else d; g=d
        for c in v:
            if c!=0: g=g.gcd(c)
        if all(c==0 for c in v): s.v=v; s.d=FP([1]); return
        l=(d//g); l=l[l.degree()]; s.v=[c//g/l for c in v]; s.d=d//g/l
    def __add__(x,y): return Q([a*y.d+b*x.d for a,b in zip(x.v,y.v)],x.d*y.d) if x.d!=y.d else Q([a+b for a,b in zip(x.v,y.v)],x.d)
    def __neg__(x): return Q([-a for a in x.v],x.d)
    def __mul__(x,y):
        a,b,c,d=x.v; e,f,g,h=y.v; return Q([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e],x.d*y.d)
    def bar(x): a,b,c,d=x.v; return Q([a,-b,-c,-d],x.d)
    def inv(x): n=sum((a*a for a in x.v),FP([0])); a,b,c,d=x.v; return Q([a*x.d,-b*x.d,-c*x.d,-d*x.d],n)
    def der(x): e=x.d.derivative(); return Q([a.derivative()*x.d-a*e for a in x.v],x.d*x.d)
    def z(x): return all(a==0 for a in x.v)
q=lambda *v:Q([FP(list(c)) if isinstance(c,(list,tuple)) else FP([c]) for c in v]); O=q(0,0,0,0); ONE=q(1,0,0,0)

# Coefficients on the left. Sparse powers of D, composition by Horner action.
def clean(p): return {i:a for i,a in p.items() if not a.z()}
def plus(a,b): return clean({j:a.get(j,O)+b.get(j,O) for j in a.keys()|b.keys()})
def left(c,p): return clean({i:c*x for i,x in p.items()})
def minus(a,b): return plus(a,left(-ONE,b))
def order(p): return max(p,default=-100)
def D(p): return plus({i+1:v for i,v in p.items()},{i:v.der() for i,v in p.items()})
def times(p,u):
    v={}
    for i in range(order(p)+1):
        if i in p: v=plus(v,left(p[i],u))
        u=D(u)
    return v
def star(p):
    z={}
    for i in range(order(p),-1,-1):
        z=left(-ONE,D(z))
        if i in p: z=plus(z,{0:p[i].bar()})
    return z
def update(M,i,j,r):
    # column j <- column j + column i r
    for a in range(4): M[a][j]=plus(M[a][j],times(M[a][i],r))
    t=star(r)
    for a in range(4): M[j][a]=plus(M[j][a],times(t,M[i][a]))
def symmetry(A,sign):
    return all(not minus(A[i][j],left(sign,star(A[j][i]))) for i in range(4) for j in range(4))
def reduce_pair(H,J):
    for step in range(120):
        n=[order(H[i][i]) for i in range(4)]
        if any(t<0 or t%2 for t in n): return n,False,step
        # Reduce the earliest unreduced column against an already reduced prefix.
        idx=sorted(range(4),key=lambda j:(n[j],j))
        candidates=[(-pos,order(H[i][j])-n[i]//2,i,j) for pos,j in enumerate(idx)
                    for i in idx[:pos] if order(H[i][j])>=n[i]]
        if not candidates:
            return n,all(2*order(J[i][j])<=n[i]+n[j]-2 for i in range(4) for j in range(4)),step
        _,_,i,j=max(candidates)
        d=order(H[i][j])
        r={d-n[i]:-(H[i][i][n[i]].inv()*H[i][j][d])}
        for A in [H,J]: update(A,i,j,r)
        assert order(H[i][j])<d
    raise AssertionError('no descent')
def empty(): return [[{} for j in range(4)] for i in range(4)]
def sample(t):
    # Positive diagonal form before an invertible sequence of shears.
    H,J=empty(),empty()
    for i in [0,1]:
        H[i][i]={0:q(i+1,0,0,0)}
        H[i+2][i+2]={0:ONE,2:-ONE}
        J[i][i+2]={0:-ONE}; J[i+2][i]={0:ONE}
    J[2][3]=J[3][2]={1:ONE}
    r=Random(t)
    for idx in range(4):
        i,j=r.sample(range(4),2)
        x=lambda:r.randint(-2,2)
        op={0:q([x(),1],x(),x(),x()),1:q(1,x(),x(),x())}
        if idx==0: op[2]=q(0,1,1,0)
        for A in [H,J]: update(A,i,j,op)
    assert symmetry(H,ONE) and symmetry(J,-ONE)
    dh=max(order(p) for row in H for p in row)
    ds,ok,steps=reduce_pair(H,J)
    assert symmetry(H,ONE) and symmetry(J,-ONE) and ok and sorted(ds)==[0,0,2,2]
    print('seed',t,'ord H',dh,'moves',steps,'orders',ds,'bound',ok,flush=True)
if __name__=='__main__':
    i,j=q(0,1,0,0),q(0,0,1,0)
    assert not (i*j+(-(j*i))).z()
    X={0:q([0,1],0,0,0)}
    assert not minus(minus(D(X),times(X,{1:ONE})),{0:ONE})
    for t in range(1094,1106): sample(t)
    H,J=empty(),empty()
    for i,sgn in enumerate([ONE,-ONE]):
        H[i][i]={0:sgn}; H[i+2][i+2]={2:-sgn,6:-ONE}
        J[i][i+2]={0:-ONE}; J[i+2][i]={0:ONE}
    H[2][3]=H[3][2]={6:-ONE}
    n,ok,count=reduce_pair(H,J)
    assert not ok or sorted(n)!=[0,0,2,2]
    print('indefinite null perturbation fails',n,ok)
