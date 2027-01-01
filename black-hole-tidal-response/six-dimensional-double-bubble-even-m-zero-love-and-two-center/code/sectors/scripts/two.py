"""Direct function-field construction of the 151 rows in the input convention.
Imports the fixed Chevalley basis, Laurent sources and Poisson primitives.
No data from a grid enters either the solve or its verification."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys,os,time,json,math
from functools import lru_cache
sys.path.insert(0,os.path.join(os.path.dirname(__file__),'input'))
import twoc_sysg as I
import g2 as g,poiss as L,flint as fl
from flint import fmpq as Q
fl.ctx.threads=1
t0=time.time()
R=fl.fmpq_mpoly_ctx.get(['x','y'])
X,Y=R.gens()
one=R.constant(1)
class F:
    __slots__='p','q'
    def __init__(self,p=0,q=one):
        if type(p)==F:self.p,self.q=p.p,p.q;return
        if not q:raise ZeroDivisionError()
        if not p:self.p,self.q=one*0,one;return
        if type(p)!=fl.fmpq_mpoly:p=Q(str(p))*one
        if q!=one:
            h=p.gcd(q)
            p,q=p/h,q/h
            c=q.leading_coefficient()
            p,q=p/c,q/c
        self.p,self.q=p,q
    def __bool__(a):return bool(a.p)
    def __add__(a,b):
        if not b:return a
        if type(b)!=F:b=F(b)
        if not a:return b
        if a.q==b.q:return F(a.p+b.p,a.q)
        return F(a.p*b.q+b.p*a.q,a.q*b.q)
    __radd__=__add__
    def __neg__(a):return F(-a.p,a.q)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not b or not a:return zero
        if type(b)!=F:b=F(b)
        return F(a.p*b.p,a.q*b.q)
    __rmul__=__mul__
    def __truediv__(a,b):
        b=F(b)
        return F(a.p*b.q,a.q*b.p)
    def __rtruediv__(a,b):return F(b)/a
    def __pow__(a,n):return F(a.p**n,a.q**n)
    def at(a,x,y):return a.p(x,y)/a.q(x,y)
zero=F()
x,y=F(X),F(Y)
def vec(H):return {j:F(c) for j,c in enumerate(g.co(H)) if c}
basis=g.Bas
structure={(i,j):vec(g.br(a,b)) for i,a in enumerate(basis) for j,b in enumerate(basis)}
def dot(A,B):return sum((a*B[i] for i,a in A.items() if i in B),zero)
def mix(*pairs):
    out={}
    for c,A in pairs:
        if c:
            for j,v in A.items():out[j]=out.get(j,zero)+v*c
    return {i:v for i,v in out.items() if v}
def br(A,B):
    return mix(*[(a*b,structure[i,j]) for i,a in A.items() for j,b in B.items() if structure[i,j]])
def trace(B):return {i:F(g.tr(a,B)) for i,a in enumerate(basis)}
def center(t):
    Z=vec(I.v);out=Z
    for j in range(1,4):
        Z=br(vec(I.fb),Z)
        out=mix((1,out),((t/8)**j/math.factorial(j),Z))
    return out
r,s=center(x),center(y)
cap=br(r,s)[13]
G=mix((2*s[13]/cap,r))
H=mix((-2*r[13]/cap,s))
W=br(G,H)
assert not (G[13]+H[13]) and not (G[13]+W[13]/2)
mass=trace(I.hp)
def comp(A):return dot(A,mass)/I.hh
m,n=comp(G)/2,comp(H)/2
M=m+n
B=3*x*x*y*y-x*x+8*x*y-y*y+3
assert not (M-B/(4*(x-y)**2))
assert not (m-(3*y*y-1)*x*(x*x-3)/(4*(x-y)**3))
z=(m-n)/(2*M)
b1,b2=[dot(A,trace(I.ym)) for A in [G,H]]
dphi=b1*(1-2*z)/dot(W,trace(I.Fm))
assert not (b1*(1-2*z)+b2*(-1-2*z))
print('mass, charge and force OK. Building rows')
# coefficient at r^-3 P_2, r^2 P_2, r P_1 or constant about z
def pairmoment(j,l):
    if (j+l)%2:return Q(0)
    if l==0:return Q(1,j+1)
    if l==1:return Q(3,j+2)
    if l==2:return Q(5,2)*(Q(3,j+3)-Q(1,j+1))
def expansion(a,h):
    # coefficient of w^h in (1-2cw+w²)^(a/2)
    for k in range((h+1)//2,h+1):
        q=math.prod(Q(a-2*r,2*r+2) for r in range(k))
        yield 2*k-h,q*math.comb(k,h-k)*(-2)**(2*k-h)
@lru_cache(None)
def far(a,b,p,l):
    h=a+b-p
    o=zero
    for j in range(h+1):
        c=sum(r*t*pairmoment(i+k,l) for i,r in expansion(a,j) for k,t in expansion(b,h-j))
        if c:o+=(F(1)/2-z)**j*(-F(1)/2-z)**(h-j)*c
    return o
def infinity(P,p,l):
    return sum((far(a,b,p,l)*Q(str(c)) for (a,b),c in P.items()),zero)
def near(P,center,p,l):
    q=Q(0)
    for (a,b),v in P.items():
        if center==2:a,b=b,a
        for j,c in expansion(b,p-a):
            q+=Q(str(v))*c*pairmoment(j,l)*(-1 if center==1 else 1)**j
    return F(q)
names=['phi1']+[f'{p}{i}{j}' for p in 'bDk' for i in ([0,1] if p=='k' else [1,2]) for j in range(4)]+['dz1','dz2']+[f'x{i}{j}' for i in (1,2) for j in range(4)]
po=[L.A2,L.z,L.one,L.u,L.v]
F0=vec(I.Fm)
# assemble the columns once over Q(x,y), independently of the proposed solution
def column(key):
    const=int(key=='rhs')
    ph=[F(int(key=='phi1')),F(int(key=='phi1'))+const*dphi]
    co=[F(const),-2*z*const,z*z*const]
    low=[mix((a,vec(I.ym))) for a in co]+[mix((a,br(Qi,F0))) for a,Qi in zip(ph,[G,H])]
    minus=list(zip(po,low))
    plus=[(P,mix((a,vec(I.yp)))) for a,P in zip(co,po) if a]
    for nm,U in zip(['A','z','1','u','v'],low):
        if not U:continue
        u,v=br(G,U),br(H,U)
        for tag,V in [('uu',br(G,u)),('vv',br(H,v)),('uv',mix((1,br(G,v)),(1,br(H,u)))),('w',br(W,U))]:
            if V and I.Gs[nm,tag]:plus.append((I.Gs[nm,tag],mix((Q(1,4),V))))
    if key[0] in 'bDk':
        P={'b1':L.u,'b2':L.v,'D1':I.dip1(),'D2':I.dip2(),'k0':L.one,'k1':L.z}[key[:2]]
        plus.append((P,vec(I.Pp[int(key[2])])))
    out=[]
    def emit(A,start=0):out.extend(A.get(i,zero) for i in range(start,14))
    def farrow(p,l):return mix(*[(infinity(P,p,l),U) for P,U in plus])
    assert not mix((1,farrow(2,2)),(-const,vec(I.yp)))
    emit(farrow(1,1));emit(farrow(0,0))
    for k,A,N,direction in [(1,G,H,-1),(2,H,G,1)]:
        def loc(p,l,terms=plus):return mix(*[(near(P,k,p,l),U) for P,U in terms if U])
        f=mix((ph[k-1],F0))
        h=mix((Q(1,2),loc(0,0,minus)),(Q(-1,2),br(N,f)))
        X0=vec(I.g0[int(key[2])]) if key.startswith('x'+str(k)) else {}
        dz=int(key=='dz'+str(k))
        # extract powers of w in ad_(N+wA)^2 h/4 + ad_(N+wA)^3 f/24
        def step(V):
            return [mix((1,br(N,b)),(1,br(A,a))) for a,b in zip([{}]+V,V+[{}])]
        C=step(step([h]));J=step(step(step([f])))
        def rem(j):return mix((1,loc(-j,0)),(Q(-1,4),C[j]),(Q(-1,24),J[j]))
        emit(loc(-3,0));emit(rem(2));emit(mix((1,loc(-2,1)),(-dz,A)))
        emit(mix((1,rem(1)),(-1,br(A,X0))))
        hi=mix((1,rem(0)),(-1,br(N,X0)),(direction*dz,N))
        xi=mix((1,f),(1,h),(1,X0),(Q(1,2),hi))
        emit(br(mix((1,A),(Q(1,2),br(A,N))),xi),9)
    out.append(m*int(key=='dz1')+n*int(key=='dz2'))
    out.append(sum((infinity(P,-3,2)*comp(U) for P,U in minus+plus if U),zero))
    return out
rows=list(zip(*(column(k) for k in names+['rhs'])))
assert len(rows)==152
# Match all coefficients with the input row generator at an exact point as a transcription check.
ref=I.system(I.sp.Rational(2,8),I.sp.Rational(-3,8))
assert names==ref['names']
for A0,B0 in zip(rows[:-1],ref['eqs']):
    assert all(w.at(2,-3)==c for w,c in zip(A0,B0))
print('151 x 36 exact input agreement at x=2 y=-3')
# Solve by sparse elimination, including the response row afterwards
def elim(w,j,row):
    if not w[j]:return w
    return [v-w[j]*u for v,u in zip(w,row)]
def size(w):return sum(len(a.p)+len(a.q) for a in w if a)
def eliminate(order,axis=None):
    work=[(i,list(r)) for i,r in enumerate(rows[:-1]) if any(r)]
    piv={};indices=[]
    det=F(1)
    for j in order:
        eligible=[(i,w) for i,w in work if w[j]]
        if not eligible:continue
        def score(item):
            c=item[1][j]
            if axis is None:return size(item[1])
            return (int(not c.p.subs({axis:0})),size(item[1]))
        index,u=min(eligible,key=score)
        indices.append(index)
        det*=u[j]
        r0=[a/u[j] if a else zero for a in u]
        piv[j]=r0
        work=[(i,w) for i,w in ((i,elim(v,j,r0)) for i,v in work) if any(w)]
    assert not work and len(piv)==31
    print('minor rows',indices,'columns',list(piv))
    print('minor numerator',det.p.factor(),'denominator',det.q.factor())
    Z=list(rows[-1])
    for j,r0 in piv.items(): Z=elim(Z,j,r0)
    assert not any(Z[:-1])
    return piv,Z,det
other=[]
for axis in ('x','y'):
    vals=(0,1) if axis=='x' else (1,0)
    test=fl.fmpq_mat([[a.at(*vals) for a in w] for w in rows[:-1]])
    rr,nr=test.rref()
    initial=[next(j for j in range(36) if rr[i,j]) for i in range(nr)]
    print('axis',axis,nr,initial)
    order=initial+[j for j in range(35) if j not in initial]
    other.append(eliminate(order,axis)[2])
piv,Z,det=eliminate(range(35))
for d in other:
    det=F(det.p.gcd(d.p))
print('gcd of three minor numerators',det.p.factor())
print('symbolic rank',len(piv),'free',[names[i] for i in range(35) if i not in piv],'K unique over function field')
sol=[zero]*35+[F(1)]
for j,r0 in reversed(list(piv.items())):sol[j]=-sum((a*b for a,b in zip(r0,sol) if a and b),zero)
assert all(not sum((a*b for a,b in zip(w,sol) if a and b),zero) for w in rows[:-1])
K=Z[-1]
assert not (K-sum((a*b for a,b in zip(rows[-1],sol) if a and b),zero))
print('direct back-substitution 151/151 identities and response OK')
data=json.load(open('twocentre_solution_numerators.json'))
beta=(s[13]*dot(r,trace(I.ym))-r[13]*dot(s,trace(I.ym)))/((x-y)/8)
for name,value in zip(names+['K'],sol[:-1]+[K]):
    dn={'phi1':(2,2),'b':(7,2),'D':(6,3),'k0':(6,1),'k1':(6,0),'dz':(3,3),'x':(4,2),'K':(8,3)}
    i,j=next(v for k,v in dn.items() if name.startswith(k))
    den=((x-y)/8)**i*beta**j
    if name.startswith('x'):den*=dot(r if name[1]=='1' else s,trace(I.ym))
    num=R.from_dict({tuple(map(int,k.split(','))):Q(v)/8**sum(map(int,k.split(','))) for k,v in data[name].items()})
    assert not (value*den-F(num)),name
print('all 35 unknowns and K match supplied numerators')
D=1/M;p=(3*x*x-1)*(3*y*y-1)/((1+x*y)*B)
cubic=27*(7*D-16)*(4+D)*p**2*(p-F(2)/3*(1-2*D))+3*(44*D**4+140*D**3-159*D**2+320*D-64)*p+2*D*(16*D**4+112*D**3+105*D**2+91*D-26)
k=K/(2*M**5)
assert not (m*n/M**2-p*(3*p+2*D-1)*(4+D)/(9*D))
assert not (k-D*(4+D)*p*cubic/486)
N=k*B**8/(x-y)**2
assert N.q==one and len(N.p)==91
print('mass and k2 identities proved; 91-term N =',N.p)
print('elapsed',time.time()-t0)
