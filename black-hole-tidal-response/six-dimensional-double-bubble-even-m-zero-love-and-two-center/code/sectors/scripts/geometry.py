"""Direct coordinate linearization. Each jet has coefficient
p/(P(t)^i P(s)^j D^k). D^-N is kept outside the jet algebra."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import flint as f,itertools,json,sys,time,math,os
from functools import lru_cache
f.ctx.threads=1
Q=f.fmpq
C=f.fmpq_mpoly_ctx.get(['t','s','a','b','c','m'],f.Ordering.degrevlex)
t,s,A,B,C0,M=C.gens()
one=C.constant(1)
D=t-s
axes=range(3)
pairs=list(itertools.combinations_with_replacement(axes,2))
def setup(E,mode,N):
    global a,b,c,m,T,U,fac,weight
    a,b,c=E
    m=mode
    weight=N
    T=(t-a)*(t-b)*(t-c)
    U=(s-a)*(s-b)*(s-c)
    fac=T,U,D
def add(*xs):
    out={}
    for x in xs:
        for i,(p,d) in x.items():
            if not p: continue
            if i in out:
                q,e=out[i]
                z=tuple(max(a,b) for a,b in zip(d,e))
                p=scale(p,d,z)+scale(q,e,z)
                d=z
            if p: out[i]=p,d
            else: del out[i]
    return out
def scale(p,d,z):
    for i in range(3):
        if z[i]>d[i]: p=p*fac[i]**(z[i]-d[i])
    return p
def lit(p,i=0,j=0,k=0,key=None):
    return {key:(p*one,(i,j,k))} if p else {}
def mul(x,*xs):
    for y in xs:
        if not y or not x: return {}
        if type(y)!=dict: y=lit(y)
        if None not in y: y,x=x,y
        p,d=y[None]
        x={k:(p*q,tuple(a+b for a,b in zip(d,e))) for k,(q,e) in x.items()}
    return x
def diff(x,i):
    if i==2: return mul({k:r for k,r in x.items() if k!=None},m)
    terms=[]
    for key,(p,d) in x.items():
        w=weight if key!=None else 0
        terms.append(lit(p.derivative(i),*d,key))
        for r in (i,2):
            h=d[r]+(w if r==2 else 0)
            if h:
                e=list(d);e[r]+=1
                terms.append(lit(-h*p*fac[r].derivative(i),*e,key))
        if key!=None:
            l,j,k=key
            terms.append(lit(p,*d,(l,j+int(i==0),k+int(i==1))))
    return add(*terms)
def clear(x):
    if not x:return {}
    z=tuple(max(e[i] for p,e in x.values()) for i in range(3))
    return {k:scale(p,d,z) for k,(p,d) in x.items()}
def linearize(at,ass,ap,ts,tp,sp,u,v):
    # diagonal metric, then vary inverse metric and lower connection separately
    g=[lit(-U,0,0,3),lit(T,0,0,3),lit(4*T*U,0,0,4)]
    iv=[lit(-D**3,0,1),lit(D**3,1),lit(D**4/4,1,1)]
    h={(0,0):mul(at,g[0]),(1,1):mul(ass,g[1]),(2,2):mul(ap,g[2]),(0,1):ts,(0,2):tp,(1,2):sp}
    h.update({(j,i):x for (i,j),x in list(h.items())})
    g0={(i,j):g[i] if i==j else {} for i in axes for j in axes}
    def lower(H,r,i,j):
        return mul(add(diff(H[j,r],i),diff(H[i,r],j),mul(diff(H[i,j],r),-1)),Q(1,2))
    G={};dG={}
    for r,i,j in itertools.product(axes,repeat=3):
        G[r,i,j]=mul(iv[r],lower(g0,r,i,j))
    for r,i,j in itertools.product(axes,repeat=3):
        dG[r,i,j]=mul(iv[r],add(lower(h,r,i,j),*(mul(h[r,q],G[q,i,j],-1) for q in axes)))
    du=[lit((t-a)*(b-c)/2,1),lit(-(s-a)*(b-c)/2,0,1),{}]
    dv=[lit((t-c)*(a-b)/2,1),lit(-(s-c)*(a-b)/2,0,1),{}]
    def cross(x,y,i,j):
        return add(mul(x[i],y[j]),mul(y[i],x[j]))
    for i,j in pairs:
        bg=[mul(cross(du,du,i,j),-1),mul(cross(dv,dv,i,j),-1),mul(cross(du,dv,i,j),-1)]
        lin=[]
        for r in axes:
            for F,l in [(G,bg),(dG,lin)]:
                l.extend([diff(F[r,i,j],r),mul(diff(F[r,i,r],j),-1)])
            for q in axes:
                for X,Y,l in [(G,G,bg),(G,dG,lin),(dG,G,lin)]:
                    l.extend([mul(X[r,r,q],Y[q,i,j]),mul(X[r,j,q],Y[q,i,r],-1)])
        assert not add(*bg)
        for x,y,z in [(u,du,dv),(v,dv,du)]:
            W=[add(mul(y[r],2),z[r]) for r in axes]
            lin.append(mul(cross([diff(x,r) for r in axes],W,i,j),-1))
        yield clear(add(*lin))
def rods(fields):
    att,ass,_,_,_,_,u,v=fields
    for row,r,e in [(add(att,mul(u,-2),mul(v,-4)),0,a),(add(ass,mul(u,-4),mul(v,-2)),1,c)]:
        sub=list(C.gens());sub[r]=e
        assert all(not x.compose(*sub) for x in clear(row).values())
def operator(i,damage=False):
    x,y,z=[(a,b,c),(c,a,b),(b,c,a)][i]
    S=lambda w:(w-x)*(w-z)
    H=lambda w:(w-y)*S(w)
    X=t*s*(2*x-y-z)-(t+s)*(x*y+x*z-2*y*z)+x*x*(y-z)+2*z*z*(x-y)
    Y=t*s*(x+y-2*z)-(t+s)*(2*x*y-x*z-y*z)+2*x*x*(y-z)+z*z*(x-y)
    Z=s*t*(s+t)-y*(s*s+t*t)-2*(x+z)*s*t+(x*y+x*z+y*z)*(s+t)-2*x*y*z
    J=lambda p,q:3*q*q-2*p*q-4*y*q+2*y*p+x*y+y*z-x*z
    g=lit(1,key=('G',0,0));h=diff(g,0);k=diff(g,1)
    w=add(mul(h,S(s)*T),mul(k,-S(t)*U))
    us=[add(w,mul(g,-X*D/2)),add(w,mul(g,Y*D/2))]
    us.append(mul(add(*us),-1))
    r=-3*(x-z)
    mix=lit(2*r*T*U,0,0,4)
    fields=[mul(g,r*m*(s-y)*S(t)),mul(g,r*m*(t-y)*S(s)),{},{},
        mul(mix,add(mul(g,J(t,s)),mul(h,-Z),mul(k,2*U))),
        mul(mix,add(mul(g,J(s,t)),mul(h,2*T),mul(k,-Z)),2 if damage else 1),
        mul(us[-i%3],m),mul(us[(1-i)%3],m)]
    if not damage: rods(fields)
    eq=add(mul(diff(h,0),T),mul(diff(k,1),-U),
        mul(h,T.derivative(0)+(t-y)*S(t).derivative(0)),
        mul(k,-U.derivative(1)-(s-y)*S(s).derivative(1)),mul(g,(4-m*m/4)*D))
    # pseudo-reduce in decreasing order G_ttt,G_tts,G_tt
    reducers=[(('G',3,0),clear(diff(eq,0))),(('G',2,1),clear(diff(eq,1))),(('G',2,0),clear(eq))]
    counts=[]
    for p in linearize(*fields):
        for lead,F in reducers:
            if lead in p and p[lead]:
                assert F[lead]==T
                p={j:T*p.get(j,0)-p[lead]*F.get(j,0) for j in p.keys()|F.keys()}
        counts.append(sum(len(x) for x in p.values() if x))
    print('operator',i,'damaged',damage,'nonzero terms after reduction',counts)
    assert all(counts) if damage else not any(counts)
def special():
    setup((A,one*0,-one),2,4)
    for k,L in enumerate(json.load(open('sol22L.json'))):
        data=dict.fromkeys(('att','aff','hts','u1','u2'),0*one)
        for label,i,j,p,q in L:
            assert q==['1']
            w=t**i*s**j
            if label!='att' and i!=j:w+=(-1 if label in ('aff','hts') else 1)*t**j*s**i
            data[label]+=w*sum(Q(y)*a**i for i,y in enumerate(p))
        A0=data['att']
        # A constant jet represents the common exp(2 phi~)/D^4 factor. Discard derivatives of the constant.
        V=lambda p,k=0:lit(p,0,0,k,('one',0,0))
        fields=[V(A0),V(-A0.compose(s,t,*C.gens()[2:])),V(data['aff']),V(data['hts']*(t-a)*(t-c)*(s-a)*(s-c),4),{},{},V(data['u1']),V(data['u2'])]
        rods(fields)
        assert all(not p.get(('one',0,0)) for p in linearize(*fields))
        top=[data[q][(3,3,0,0,0,0)] for q in ('u1','u2')]
        assert top==[1-k,k]
        print('22 symbolic',k,'6/6 zero, rods OK, top',top)
if __name__=='__main__':
    setup((A,B,C0),M,0)
    for i in range(3): operator(i)
    operator(0,True)
    special()
