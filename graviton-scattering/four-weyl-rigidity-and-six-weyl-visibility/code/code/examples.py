# Ring H(x)[D], H(x) = quaternions over Q(x), D x = x D + 1, involution (conjugation, D* = -D): a skew field with positive norm.
# The reduction sees H and J only and must return orders (0,0,2,2) and ord J_ab <= (n_a+n_b)/2-1.
if not __debug__: raise SystemExit("disabled assertions: remove -O, -OO or PYTHONOPTIMIZE")
import random,sys
from flint import fmpq_poly as FP
from math import comb
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1); T=int(sys.argv[2]) if len(sys.argv)>2 else 5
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
def tr(p):
    p=list(p)
    while p and p[-1].z(): p.pop()
    return p
add=lambda p,r:tr([(p[i] if i<len(p) else O)+(r[i] if i<len(r) else O) for i in range(max(len(p),len(r)))]); neg=lambda p:[-c for c in p]; dg=lambda p:len(p)-1
def mul(p,r):
    o=[O]*max(0,len(p)+len(r)-1); ds=[list(r)]
    for _ in p: ds.append([c.der() for c in ds[-1]])
    for i,a in enumerate(p):
        if a.z(): continue
        for t in range(i+1):
            k=q(comb(i,t),0,0,0)*a
            for j,b in enumerate(ds[t]):
                if not b.z(): o[i-t+j]=o[i-t+j]+k*b
    return tr(o)
def star(p):
    r=[]
    for i,a in enumerate(p):
        if not a.z(): r=add(r,mul([O]*i+[q((-1)**i,0,0,0)],[a.bar()]))
    return r
def quo(a,b):
    s=[]; a=list(a); iv=b[-1].inv()
    while len(a)>=len(b): m=[O]*(len(a)-len(b))+[iv*a[-1]]; s=add(s,m); a=add(a,neg(mul(b,m)))
    return s
n=4
def col(M,j,i,r):
    for a in range(n): M[a][j]=add(M[a][j],neg(mul(M[a][i],r)))
    s=star(r)
    for c in range(n): M[j][c]=add(M[j][c],neg(mul(s,M[i][c])))
def reduce(H,J):
    k=0
    while 1:
        ds=[dg(H[i][i]) for i in range(n)]
        if min(ds)<0: return None
        mv=next(((i,j) for i in sorted(range(n),key=lambda t:ds[t]) for j in range(n) if j!=i and ds[j]>=ds[i] and dg(H[i][j])>=ds[i]),None)
        if mv is None: return ds,k
        i,j=mv; r=quo(H[i][j],H[i][i]); col(H,j,i,r); col(J,j,i,r); k+=1
rq=lambda:random.randint(-2,2); lin=lambda:q([rq(),rq()],rq(),rq(),rq()); good=0; pos=lambda:q([random.randint(1,3),0,random.randint(0,1)],0,0,0); mh=mj=0
for t in range(T):
    H=[[[] for _ in range(n)] for _ in range(n)]; J=[[[] for _ in range(n)] for _ in range(n)]
    for i in (0,1): H[i][i]=[pos()]; H[2+i][2+i]=add(neg(mul([O,ONE],mul([pos()],[O,ONE]))),[pos()]); J[i][2+i]=[-ONE]; J[2+i][i]=[ONE]
    e=lin(); H[2][3]=[e]; H[3][2]=[e.bar()]; J[2][3]=[O,ONE]; J[3][2]=[O,ONE]
    for _ in range(3): i,j=random.sample(range(n),2); r=tr([lin()]+[random.choice((q(0,1,0,0),q(1,0,1,0),q([0,1],0,0,1)))]); col(H,j,i,r); col(J,j,i,r)
    dh=max(dg(p) for r in H for p in r); dj=max(dg(p) for r in J for p in r); mh=max(mh,dh); mj=max(mj,dj)
    sym=all(add(H[i][j],neg(star(H[j][i])))==[] and add(J[i][j],star(J[j][i]))==[] for i in range(n) for j in range(n)); res=reduce(H,J); ds,k=res if res else ([-1]*4,0)
    ok=sym and sorted(ds)==[0,0,2,2] and all(2*dg(J[a][b])<=ds[a]+ds[b]-2 for a in range(n) for b in range(n) if J[a][b]); good+=ok
    print(f'   disguised orders H {dh}, J {dj}; {k} steps -> H {ds}; self-adjoint input {sym}; bound met {ok}',flush=True)
a,b=q(0,1,0,0),q(0,0,1,0); print(f'{good} of {T} recovered; coefficients do not commute:',not (a*b+(-(b*a))).z(),f'; largest orders H {mh}, J {mj}')
assert good==T
