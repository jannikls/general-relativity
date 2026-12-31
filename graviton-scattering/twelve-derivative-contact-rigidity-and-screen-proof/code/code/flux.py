"""Time-dependent light-front tests. Exact Q(v) and its first u-jet, evaluated at u=0."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq_poly as P, fmpq as Q
import random
from math import comb
from itertools import product
class Rat:
    __slots__='n','d'
    def __init__(self,n=0,d=1):
        n=P(n); d=P(d)
        assert d
        if d.degree()>0:
            g=n.gcd(d); n=n//g; d=d//g
        c=d[d.degree()]
        self.n=n/c; self.d=d/c
    def __neg__(s): return Rat(-s.n,s.d)
    def __add__(s,x): return Rat(s.n*x.d+x.n*s.d,s.d*x.d)
    def __mul__(s,x): return Rat(s.n*x.n,s.d*x.d)
    def inv(s): return Rat(s.d,s.n)
    def dv(s): return Rat(s.n.derivative()*s.d-s.n*s.d.derivative(),s.d*s.d)
    def __bool__(s): return bool(s.n)
Z=Rat()
class Jet:
    __slots__='p','t'
    def __init__(s,p,t=Z): s.p=p;s.t=t
    def __add__(s,x): return Jet(s.p+x.p,s.t+x.t)
    def __neg__(s): return Jet(-s.p,-s.t)
    def __mul__(s,x): return Jet(s.p*x.p,s.p*x.t+s.t*x.p)
    def inv(s):
        i=s.p.inv()
        return Jet(i,-i*s.t*i)
    def __bool__(s): return bool(s.p) or bool(s.t)
    def dv(s): return Jet(s.p.dv(),s.t.dv())
def c(a): return Jet(Rat(a))
zero=c(0)
def clean(a):
    while a and not a[-1]: a.pop()
    return a
def add(*args):
    v=[zero]*max(map(len,args))
    for a in args:
        for i,f in enumerate(a): v[i]=v[i]+f
    return clean(v)
def neg(a): return [-x for x in a]
def mul(a,b):
    if not a or not b: return []
    out=[zero]*(len(a)+len(b)-1)
    for t in range(len(a)):
        for i in range(t,len(a)):
            if not a[i]: continue
            x=a[i]*c(comb(i,t))
            for j,y in enumerate(b):
                if y: out[i+j-t]=out[i+j-t]+x*y
        b=[x.dv() for x in b]
    return clean(out)
def adj(a):
    terms=[mul([zero]*i+[c((-1)**i)],[x]) for i,x in enumerate(a)]
    return add(*terms) if terms else []
def quotient(b,a):
    out=[]
    while len(b)>=len(a):
        top=[zero]*(len(b)-len(a))+[a[-1].inv()*b[-1]]
        out=add(out,top); b=add(b,neg(mul(a,top)))
    return out
def mat(f): return [[f(i,j) for j in range(2)] for i in range(2)]
def mm(A,B): return mat(lambda i,j:add(*(mul(A[i][k],B[k][j]) for k in range(2))))
def star(A): return mat(lambda i,j:adj(A[j][i]))
def combine(A,B,sign=1): return mat(lambda i,j:add(A[i][j],B[i][j] if sign==1 else neg(B[i][j])))
def jet(A,f): return mat(lambda i,j:clean([Jet(f(x)) for x in A[i][j]]))
def du(A): return jet(A,lambda x:x.t)
def at(A): return jet(A,lambda x:x.p)
def order(A): return max(len(x) for r in A for x in r)-1
def check(J,H):
    assert order(combine(J,star(J)))==-1
    return order(combine(combine(H,star(H),-1),du(J)))==-1
def transform(J,H,W):
    B=at(W)
    return mm(star(W),mm(J,W)),mm(star(B),combine(mm(H,B),mm(at(J),du(W)),-1))
def elem(i,X): return mat(lambda a,b:[c(1)] if a==b else X if a==i else [])
def sample(R,indef=False):
    draw=lambda:R.randint(-3,3)
    def fun(): return Jet(Rat([draw() or 1,draw()]),Rat([draw(),draw()]))
    half=c(Q(1,2))
    def sk(a): return [half*a.dv(),a]
    a,b=fun()*fun(),fun()*fun(); a,b=a*a,b*b
    J=[[sk(a),[]],[[],sk(b)]]
    e,f,h=fun(),fun(),fun()
    H=at([[[f,e.dv(),e],[h]],[[h],[e,f.dv(),f]]])
    if indef:
        J=[[sk(c(1)),[]],[[],sk(c(-1))]]
        H=mat(lambda i,j:[zero]*4+[c(1)])
    original=check(J,H)
    G=combine(H,mat(lambda i,j:[half*x for x in du(J)[i][j]]),-1)
    assert check(J,G)
    for j in range(2 if indef else 3):
        W=elem(j%2,[fun() for i in range(R.randint(2,3))])
        _,H=transform(J,H,W)
        J,G=transform(J,G,W)
        assert check(J,G)
    before=order(J),order(H),order(G)
    count=0
    while True:
        d=[len(J[i][i])-1 for i in range(2)]
        assert min(d)>=0 and count<=60
        i=int(d[0]>d[1])
        if len(J[i][1-i])<=d[i]: break
        W=elem(i,neg(quotient(J[i][1-i],J[i][i])))
        _,H=transform(J,H,W)
        J,G=transform(J,G,W)
        count+=1
    assert check(J,G)
    assert d==[1,1]
    if indef: assert order(G)==4
    else: assert not original and order(H)<=2 and order(G)<=2
    print('input conserved',original,'initial orders J,H,Hfixed',before,'moves',count,'output',d,order(H),order(G),'fixed conserved',check(J,G),flush=True)
for seed in (1,2):
    rng=random.Random(seed)
    for j in range(4): sample(rng)
    sample(rng,True)
