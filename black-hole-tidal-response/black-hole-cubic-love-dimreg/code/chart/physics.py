"""Independent harmonic reduction of EEBB. No input from the restricted solver."""
from flint import fmpq as Q, fmpq_poly as Polynomial,ctx
from functools import cache
from itertools import product
import json,sys
ctx.threads=1
cap=10
class J:
    """Absolute precision Laurent jets. Only denominators with known lead allowed."""
    def __init__(self,x=0,v=0,p=cap):
        self.p=min(p,cap)
        a=x if isinstance(x,Polynomial) else Polynomial([x])
        if not a or v>=self.p:
            self.a=Polynomial();self.v=self.p;return
        while not a[0]:
            a=a.right_shift(1);v+=1
        self.v=min(v,self.p)
        self.a=a.truncate(self.p-self.v)
    def __neg__(self):return J(-self.a,self.v,self.p)
    def __add__(self,y):
        if isinstance(y,(int,Q)):y=J(y)
        if not isinstance(y,J):return NotImplemented
        v=min(self.v,y.v)
        return J(self.a.left_shift(self.v-v)+y.a.left_shift(y.v-v),v,min(self.p,y.p))
    __radd__=__add__
    def __sub__(self,y):return self+-y
    def __rsub__(self,y):return y+-self
    def __mul__(self,y):
        if isinstance(y,(int,Q)):return J(self.a*y,self.v,self.p)
        if not isinstance(y,J):return NotImplemented
        return J(self.a*y.a,self.v+y.v,min(self.p+y.v,y.p+self.v))
    __rmul__=__mul__
    def __truediv__(self,y):
        if isinstance(y,(int,Q)):return self*(Q(1)/y)
        assert y.a
        limit=min(self.p-y.v,y.p-2*y.v+self.v,cap)
        v=self.v-y.v
        c=[]
        for i in range(limit-v):
            c.append((self.a[i]-sum(y.a[j]*c[i-j] for j in range(1,min(i+1,len(y.a)))))/y.a[0])
        return J(Polynomial(c),v,limit)
    def __rtruediv__(self,y):return J(y)/self
    def __getitem__(self,i):
        assert i<self.p,(i,self.p)
        return Q(0) if i<self.v else self.a[i-self.v]
    def __pow__(self,n):
        return J(1) if n==0 else self*(self**(n-1))
    def __repr__(self):return f'({self.a})h^{self.v}+O(h^{self.p})'
h=J(1,1);s=h+1;n=s+1;k=n/s
def L(l):return l*(l+s)
def V(l):return (l+1)*(l+h) if l else J()
zero=(0,0,0)
@cache
def moment(e):
    i,j,r=e
    if i!=j or r%2:return J()
    a=J(1)
    for t in range(i):a=a*(2*t+2)/(n+1+2*t)
    for t in range(r//2):a=a*(2*t+1)/(n+1+2*i+2*t)
    return a
class Poly(dict):
    def __init__(self,x=0):
        if isinstance(x,dict):super().__init__((e,t) for e,t in x.items() if t.a)
        elif isinstance(x,J):super().__init__({zero:x} if x.a else {})
        else:super().__init__({zero:J(x)} if x else {})
    def __add__(self,y):
        if not isinstance(y,Poly):y=Poly(y)
        a=dict(self)
        for e,t in y.items():a[e]=a.get(e,J())+t
        return Poly(a)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,y):return self+-y
    def __rsub__(self,y):return y+-self
    def __mul__(self,y):
        if not isinstance(y,Poly):return Poly({e:t*y for e,t in self.items()})
        a={}
        for (i,j,r),t in self.items():
            for (p,q,b),u in y.items():
                e=(i+p,j+q,r+b);a[e]=a.get(e,J())+t*u
        return Poly(a)
    __rmul__=__mul__
    def __pow__(self,m):return Poly(1) if m==0 else self*self**(m-1)
    def diff(self,i):
        return Poly({e[:i]+(e[i]-1,)+e[i+1:]:t*e[i] for e,t in self.items() if e[i]})
    def mean(self):return sum((t*moment(e) for e,t in self.items()),J())
    def check(self):assert all(x.v>=3 for x in self.values()),self
idx=range(3)
X=[Poly({tuple(int(i==j) for j in idx):J(1)}) for i in idx]
a,b,c=X
def matrix(f):return [[f(i,j) for j in idx] for i in idx]
G=matrix(lambda i,j:(2 if i+j==1 else int(i==j==2))-X[i]*X[j])
def grad(y):return [y.diff(i) for i in idx]
def raised(v):return [sum(G[i][j]*v[j] for j in idx) for i in idx]
def dot(v,w):return sum(t*u for t,u in zip(raised(v),w))
def div(v):return sum(G[i][j]*v[j].diff(i) for i in idx for j in idx)-n*sum(x*t for x,t in zip(X,v))
def ext(v):return matrix(lambda i,j:v[j].diff(i)-v[i].diff(j))
def delta(F):
    return [s*sum(X[i]*F[i][j] for i in idx)-sum(G[i][l]*F[i][j].diff(l) for i in idx for l in idx) for j in idx]
def scale(v,r):return [x*r for x in v]
def vadd(v,w):return [x+y for x,y in zip(v,w)]
def proj(v,js):
    # Newton deflation, highest to lowest, independently on each forcing.
    left=v;out={};modes=list(js)
    for j in reversed(modes):
        z=left
        for u in modes:
            if u>=j:break
            z=scale(vadd(delta(ext(z)),scale(z,-V(u))),1/(V(j)-V(u)))
        for x in vadd(delta(ext(z)),scale(z,-V(j))):x.check()
        if j:div(z).check()
        out[j]=z
        left=vadd(left,scale(z,-1))
    for x in left:x.check()
    return out
@cache
def Y(l,m):
    r=a**max(m,0)*b**max(-m,0);d=(l-abs(m))//2
    assert 2*d==l-abs(m)
    coeff=J(1);y=Poly()
    for i in range(d,-1,-1):
        y+=coeff*r*(a*b)**i
        if i:coeff=coeff*(-4*i*(abs(m)+i))/(L(l)-L(abs(m)+2*i-2))
    (div(grad(y))+L(l)*y).check()
    return y
def split(y,w,m):
    terms={}
    for l in range(w,abs(m)-1,-2):
        u=y.get(((l+m)//2,(l-m)//2,0),J())*Y(l,m)
        terms[l]=u;y-=u
    y.check();return terms
@cache
def B(l,m):
    seed=Y(l-1,m)
    z=proj([-b*seed,a*seed,Poly()],[0]+list(range(l%2 or 2,l+1,2)))[l]
    t=z[int(m<0)][(max(m-1,0) if m else 0,max(-m-1,0) if m else 1,0)]
    return scale(z,1/t)
# Series in z=x^(-s), with radial powers carried separately.
N=21
class R(list):
    def __iadd__(self,y):return self+y
    def __init__(self,items=()):
        super().__init__(x if isinstance(x,J) else J(x) for x in items)
        self.extend([J()]*(N-len(self)))
    def d(self,w):return R(t*(w-i*s) for i,t in enumerate(self))
    def __add__(self,y):
        return R(x+v for x,v in zip(self,y)) if isinstance(y,R) else self+R([y])
    __radd__=__add__
    def __neg__(self):return R(-x for x in self)
    def __sub__(self,y):return self+-y
    def __rsub__(self,y):return y+-self
    def __mul__(self,y):
        if not isinstance(y,R):return R(x*y for x in self)
        u=R()
        for i,x in enumerate(self):
            if x.a:
                for j,v in enumerate(y[:N-i]):
                    if v.a:u[i+j]+=x*v
        return u
    __rmul__=__mul__
    def shift(self,r):return R([0]*r+self[:N-r]) if r else self
    def check(self,lo=2):assert all(x.v>=lo for x in self),[(i,t) for i,t in enumerate(self) if t.v<lo][:2]
Z=R([0,1]);D=1-Z*Z;M=s*(1+Z*Z)
def binomial(alpha,sign):
    r=R([1])
    for i in range(1,N):r[i]=r[i-1]*(alpha+1-i)*sign/i
    return r
Rad=binomial(k+h/s,-1)*binomial(-k+h/s,1)
S=Rad*R([1,0]*10+[1])
# D y'' + b(z)y' + c(z)y = source, all operators Euler derivatives.
def ode(w,b,c,src,lead=0):
    y=R()
    for i in range(N):
        q=w-i*s
        r=src[i]
        if i>=2:r+=y[i-2]*(q+2*s)**2
        for j in range(1,i+1):
            if b[j].a or c[j].a:r-=y[i-j]*((q+j*s)*b[j]+c[j])
        den=q*q+b[0]*q+c[0]
        if not den.a:
            assert i in (0,1) and r.v>=3,(w,i,r)
            y[i]=J(lead)
        else:y[i]=r/den
    (D*y.d(w).d(w)+b*y.d(w)+c*y-src).check()
    return y
@cache
def magnetic(l):
    return maxwell(l+1,l,R(),1)
def maxwell(w,j,src,lead=0):
    # Divide by R and clear D. D (log R)' = 2 n z + 2 h z².
    b=D*(h-1)+2*n*Z+2*h*Z*Z
    return ode(w,b,R([-V(j)]),binomial(1-k-h/s,-1)*binomial(1+k-h/s,1)*src,lead)
@cache
def electric(l):
    # Solve the linear trace equation. Its growing root l-s fixes c[1].
    cc=R([0,-k/(l-1)])
    for i in range(3,N,2):
        q=l-i*s
        cc[i]=cc[i-2]*(q+2*s)*(q+s)/((q+s)*(q+2*s)-L(l))
    # Momentum constraint, with u=-hc.
    t=D*cc.d(l)+h*cc
    f=R(-v/k for v in t[1:])
    assert f[0][0]==1
    eq=D*f.d(l).d(l)+M*f.d(l)-L(l)*f+2*s*s*Z*cc.d(l)
    R(eq[:-1]).check()
    return f,cc
def logs(l):
    f,u=electric(l)
    return 2*k*f+2*h*u,2*k*f-2*u
def polar(l,r,j):
    w=l+r;A,B,C=L(l),L(r),L(j)
    f,x=electric(l);g,y=electric(r)
    T=k*(f*g+h*s*x*y)
    tr=2*s*(A+B-2*s*s)*x*y+4*s*D*x.d(l)*y.d(r)+(A+B-C)/n*T
    if j>=2:
        coeff=((C*C-(A-B)**2)/2+C*(A+B-C)/n)*n/(s*C*(C-n))
        H=-coeff*T
        u=ode(w,M+n+h,R([2*s*s-C]),(2*s+C/n)*H+H.d(w)-tr)
    else:
        u=R()
        H=R(v/(w-i*s+2*s+C/n) for i,v in enumerate(tr))
    source=-s*Z*(2*s*u-H).d(w)-2*s*(D*(x.d(l)*g.d(r)+y.d(r)*f.d(l))+B*x*g+A*y*f)
    phi=ode(w,M,R([-C]),source)
    return 2*k*phi-H+2*h*u,2*k*phi+H-2*u
def pairterms(l,r,d,e,Y1,Y2,v1,v2):
    # Two distinct orderings even when both incident modes are identical.
    P=scale(v1,Y1);D1=delta([scale(row,Y1) for row in ext(v1)])
    Qv=scale(v2,Y2);D2=delta([scale(row,Y2) for row in ext(v2)])
    top=min(l+d,r+e)
    js=lambda x:[0]+list(range(x%2 or 2,x+1,2))
    pp,dd=proj(P,js(l+d)),proj(D1,js(l+d))
    qq,ee=proj(Qv,js(r+e)),proj(D2,js(r+e))
    return {j:[dot(pp[j],qq[j]).mean(),dot(pp[j],ee[j]).mean(),dot(dd[j],qq[j]).mean(),dot(dd[j],ee[j]).mean()] for j in js(top)}
def cross(l,r,d,e,grams,tilt=False):
    a=magnetic(d);b=magnetic(e)
    x,y=logs(l);xx,yy=logs(r)
    f=Rad*x*a.d(d+1);g=S*y*a
    ff=Rad*xx*b.d(e+1);gg=S*yy*b
    w=l+d+1
    total=R();ct=R();info={};flux=R();test=Rad*xx*b
    for j,(aa,ab,ba,bb) in grams.items():
        if j==0:
            assert min(ab.v,ba.v,bb.v)>=3
            total-=aa*ff*x*a.d(d+1);flux-=aa*test*x*a.d(d+1);continue
        # The top source vanishes only in combination at order zero.
        src=-f.d(w+h-1)
        if j==w-1:
            U=maxwell(w,j,aa*src+ba*g)
            W=maxwell(w,j,ab*src+bb*g)
        else:
            u=maxwell(w,j,src);v=maxwell(w,j,g)
            U=aa*u+ba*v;W=ab*u+bb*v
        total+=ff*U.d(w)+gg*W
        flux+=test*U.d(w)
        if tilt and j==2:
            ru,rv=u[2][-1],v[2][-1]
            assert min((u-ru*a.shift(2)*(1/h))[i].v for i in range(N))>=0
            (v-rv*a.shift(2)*(1/h)).check(0)
            (u+ba/aa*v).check(0)
            gram=bb-ab*ba/aa
            ev=2*gram*gg*v;ect=2*gram*rv*gg*a
            ct=(ru*aa+rv*ba)*ff*a.d(d+1)+(ru*ab+rv*bb)*gg*a
            (ev-ect.shift(2)*(1/h)).check(1)
            assert gram.v==1 and ect[7].v>=2 and ev[9].v>=1
            info=dict(rP=ru,rD=rv,gram=gram[1],evPrime=ev[9][1],ct2=ect[7][2],delta=(ev[9][1]/8-ect[7][2]/6)/4)
    return total,ct,info,flux
def extract(I,terms,W):
    sub=I;pp=I[W+1][1]/W
    for m,c in terms:
        assert c[W+1-m].v>=2
        sub-=c.shift(m)*(1/h)
        pp-=c[W+1-m][2]/(W-m)
    sub.check(0)
    assert I[W+1].v>=1 and sub[W+1].v>=1
    def F(t):return sum(y[0]*t**abs(W+1-i)/(W+1-i) for i,y in enumerate(sub) if i!=W+1)
    H,Hm=F(1),F(-1)
    return dict(H=H,Hm=Hm,rawPrime=I[W+1][1],Iprime=sub[W+1][1],I0=[str(x[0]) for x in sub],sym=(Hm-H)/8,ms=(pp-H)/4)
def show(**items):print(json.dumps(items,default=str,sort_keys=True),flush=True)
def tilted():
    Y0=a*a;v=[Poly(),-b*c,b*b];div(v).check()
    (dot(v,v)-b**4).check()
    for x in vadd(delta(ext(v)),scale(v,-V(2))):x.check()
    norm=(Y0*Y0*dot(v,v)).mean()
    ang=sum(G[i][j]*dot(ext(v)[i],ext(v)[j]) for i in idx for j in idx)*Q(1,2)
    (ang+9*b**4).check()
    P=scale(v,Y0);D0=delta([scale(row,Y0) for row in ext(v)])
    for x in vadd(vadd(D0,scale(P,-12-3*h)),[Poly(),Poly(),12*a*b]):x.check()
    grams=pairterms(2,2,2,2,Y0,Y0,v,v)
    for i,(p,q) in enumerate([(P,P),(P,D0),(D0,P),(D0,D0)]):
        assert (sum(g[i] for g in grams.values())-dot(p,q).mean()).v>=5
    assert all((u[1]-u[2]).v>=5 for u in grams.values())
    exchange,ct,out,_=cross(2,2,2,2,grams,True)
    wave=magnetic(2);(wave-R([1,3,3,1])).check(1)
    r,q=logs(2);rr,qq=polar(2,2,4)
    # Compare every cross-space bilinear, including the null direction.
    left=proj(P,[0,2,4]);right=proj(D0,[0,2,4])
    for j in left:
        for i in left:
            if j!=i:
                for u,v in product((left[j],right[j]),(left[i],right[i])):
                    assert dot(u,v).mean().v>=5
    I=norm*(Rad*(rr+r*r)*wave.d(3)*wave.d(3)-9*S*(qq+q*q)*wave*wave)+2*exchange
    out.update(extract(I,[(2,2*ct)],8))
    out['v2']=2*ct[7][2];out['projected']=out['ms']-out['delta']
    out['grams']=[[str(grams[j][i][0]) for i in (0,1,3)] for j in (0,2,4)]
    out['jets']={j:[[str(x[t]) for t in range(3)] for x in grams[j]] for j in grams}
    show(id='tilt',**out)
    return out
# Symmetric tensors stored as t*Omega + H_ij dx^i dx^j.
def combine(T,U,r=1):
    return T[0]+r*U[0], matrix(lambda i,j:T[1][i][j]+r*U[1][i][j])
def times(T,r):return T[0]*r,matrix(lambda i,j:T[1][i][j]*r)
def dyad(v,w):return Poly(),matrix(lambda i,j:v[i]*w[j]+w[i]*v[j])
def lie(v):
    return -2*sum(x*u for x,u in zip(X,v)),matrix(lambda i,j:v[i].diff(j)+v[j].diff(i))
def trace(H):return sum(G[i][j]*H[i][j] for i in idx for j in idx)
def tensorprod(T,U):
    t,F=T;u,H=U
    return (t*(n*u+trace(H))+u*trace(F)+sum(G[i][j]*dot(F[i],H[j]) for i in idx for j in idx)).mean()
def testTT(T):
    t,H=T
    (trace(H)+n*t).check()
    for i in idx:(t.diff(i)+div(H[i])-sum(x*v for x,v in zip(X,H[i]))).check()
def conjugate(T):
    def bar(y):return Poly({(j,i,r):v for (i,j,r),v in y.items()})
    return bar(T[0]),matrix(lambda i,j:bar(T[1][(1-i)%3][(1-j)%3]))
def ttpart(l,r,x,y,parts):
    A,B=L(l),L(r)
    T=dyad(grad(x),grad(y))
    for j,u in parts.items():
        C=L(j)
        T=(T[0]-(A+B-C)/n*u,T[1])
        if j>=2:
            coef=((C*C-(A-B)**2)/2+C*(A+B-C)/n)*n/(s*C*(C-n))
            T=combine(T,lie(grad(u)),-coef/2)
            T=(T[0]-C/n*coef*u,T[1])
    # Divergence of the dyad in the coexact sector is (B-A) x dy.
    waves=proj(scale(grad(y),x),[0]+list(range(1+(l+r)%2,l+r,2)))
    if l!=r:
        for j,v in waves.items():
            if j>=2:T=combine(T,lie(v),(B-A)/(V(j)-2*s))
    testTT(T)
    return T,waves
def tensors(l,r,x,y,parts,m):
    T,waves=ttpart(l,r,x,y,parts)
    channels=[]
    def add(T,j,amplitude):
        z=T[0].get((max(0,m),max(0,-m),0),J())
        if z.v>=3:
            T[0].check()
            for row in T[1]:
                for t in row:t.check()
            return
        assert z.v==0
        U=times(T,1/z);norm=tensorprod(U,conjugate(U))
        assert norm.v==1
        channels.append((j,U,norm,amplitude*z))
    if (l,r)==(3,3) and not m:
        U=Y(2,0)
        lower,_=ttpart(2,2,U,U,split(U*U,4,0))
        proj2=tensorprod(T,lower)/tensorprod(lower,lower)
        add(lower,2,proj2);T=combine(T,lower,-proj2)
        assert tensorprod(T,lower).v>=4
    add(T,l+r-2,J(1))
    return channels,waves
def shift(v,w,du):return sum(raised(v)[i]*dot(w,du[i]) for i in idx).mean()
def standard(i,legs):
    (l,m),(r,q),(d,t),(e,u)=legs
    assert m+q+t+u==0
    x,y,v,w=Y(l,m),Y(r,q),B(d,t),B(e,u)
    A,H=magnetic(d),magnetic(e)
    Ap,Hp=A.d(d+1),H.d(e+1)
    f,g=ext(v),ext(w)
    rv=dot(v,w)
    forms=matrix(lambda i,j:dot(f[i],g[j])+dot(g[i],f[j]))
    ang=trace(forms)*Q(1,4)
    parts=split(x*y,l+r,m+q)
    h1,h2=logs(l);h3,h4=logs(r)
    rr=(x*y*rv).mean()*h1*h3
    qq=(x*y*ang).mean()*h2*h4
    for j,basis in parts.items():
        if not basis:continue
        dr,dq=polar(l,r,j)
        rr+=(basis*rv).mean()*dr;qq+=(basis*ang).mean()*dq
    I=rr*Rad*Ap*Hp+qq*S*A*H
    flux=rr*Rad*Ap*H
    channels,vecs=tensors(l,r,x,y,parts,m+q)
    a0,c0=electric(l);a1,c1=electric(r)
    current=k*(a0.d(l)*a1-a1.d(r)*a0+h*s*(c0.d(l)*c1-c1.d(r)*c0))
    for j,vec in vecs.items():
        if j>=2 and l!=r:
            I-=2/(V(j)-2*s)*Rad*current*(shift(vec,v,g)*Ap*H+shift(vec,w,f)*Hp*A)
            flux-=2/(V(j)-2*s)*Rad*current*shift(vec,w,f)*H*A
    terms=[];strongterms=[];diagnostic={}
    for j,T,norm,amplitude in channels:
        # Project the two Einstein sources separately, with the opposite
        # charge as dual. Remove the complete shifted tensor profile.
        P=tensorprod(T,dyad(v,w))/2
        Qv=tensorprod(T,(Poly(),forms))/2
        source=-2*amplitude*k*(a0*a1+h*s*c0*c1)
        EE=ode(l+r,M,R([-L(j)]),source)
        magstress=(P*Ap*Hp*Rad+Qv*A*H*S)
        extra=binomial(h/s,-1)*binomial(h/s,1)
        rb=J()
        if j<=d+e-2:
            BB=ode(d+e,M,R([-L(j)]),2*extra*magstress*(1/norm))
            rb=BB[d+e-j]
            (BB-rb[-1]*(1/h)*ode(j,M,R([-L(j)]),R(),1).shift(d+e-j)).check(0)
        radial=P*Ap*H*Rad
        flux-=radial*EE
        I-=magstress*EE
        re=EE[l+r-j][-1];hom=ode(j,M,R([-L(j)]),R(),1)
        (EE-re*(1/h)*hom.shift(l+r-j)).check(0)
        terms.append((l+r-j,-re*hom*magstress))
        strongterms.append((l+r-j,-re*hom*magstress+(re*hom*radial).d(j+d+e+s)))
        diagnostic[j]=[re,rb[-1],norm[1],terms[-1][1][d+e+j+1][2]]
    for l1,l2,y1,y2 in [(l,r,x,y),(r,l,y,x)]:
        grams=pairterms(l1,l2,d,e,y1,y2,v,w)
        part,_,_,flow=cross(l1,l2,d,e,grams)
        I+=part
        flux+=flow
    W=l+r+d+e
    out=extract(I,terms,W)
    strong=extract(I-flux.d(W+s),strongterms,W)
    assert (strong['ms'],strong['sym'])==(out['ms'],out['sym'])
    out['strong']=strong
    out['delta']=out['ms']-(1+(Q(1,d)+Q(1,e))/W)*out['sym']
    check=sum(e*b/(1080 if j==2 else 21000) for j,(e,b,_,_) in diagnostic.items())
    assert out['delta']==check,(i,out['delta'],check)
    show(id=i,tensors=diagnostic,legs=','.join(f'{z}{l}{m}' for z,(l,m) in zip('EEBB',legs)),**out)
    return out
cases={
0:((2,0),(3,1),(2,1),(3,-2)),
3:((3,1),(3,-1),(2,1),(2,-1)),
4:((2,0),(2,2),(2,-1),(2,-1)),
5:((2,0),(2,2),(3,0),(3,-2)),
6:((3,3),(3,-1),(2,-1),(2,-1)),
7:((2,2),(3,1),(2,-1),(3,-2)),
8:((2,0),(2,2),(2,1),(4,-3)),
10:((2,0),(2,2),(4,1),(4,-3)),
11:((2,0),(2,2),(3,0),(5,-2)),
12:((2,2),(3,1),(3,-2),(4,-1)),
13:((2,2),(2,2),(3,-2),(3,-2)),
14:((2,0),(3,-1),(2,1),(3,0)),
16:((2,0),(2,2),(2,-1),(6,-1)),
17:((2,0),(2,0),(2,1),(2,-1)),
18:((2,2),(2,-2),(2,1),(2,-1)),
20:((2,2),(3,-1),(2,1),(3,-2)),
21:((2,-2),(3,3),(2,1),(3,-2)),
23:((2,2),(2,2),(4,1),(6,-5))}
if __name__=='__main__':
    rows={i:standard(i,legs) for i,legs in cases.items()}
    tilt=tilted()
    # STF matrices in the A,B,C null basis. Take i out of each B matrix.
    from flint import fmpq_mat as Matrix
    metric=Matrix([[0,2,0],[2,0,0],[0,0,1]])
    def op(i,j,z):
        return Matrix(matrix(lambda p,q:z*(int((i,j)==(p,q))+int((j,i)==(p,q)))))*metric
    E=op(0,0,1);Ec=op(1,1,1)
    E0=op(0,1,Q(1,3))-op(2,2,Q(2,3))
    W=op(1,1,Q(-3,4));U=op(0,2,Q(-3,2));Uc=op(1,2,Q(3,2))
    def tr(x):return sum(x[i,i] for i in idx)
    def columns(x,y,v,w):
        t=[Q(0)]*3
        for f,g in [(x,y),(y,x)]:
            for a0,b0 in [(v,w),(w,v)]:
                t[0]-=tr(f*g)*tr(a0*b0)
                t[1]-=tr(f*a0)*tr(g*b0)
                t[2]-=2*tr(f*g*a0*b0-f*a0*g*b0)
        return t
    # Check the Hodge normalization using the physical two-plane extension.
    for i,x in enumerate(vadd(B(2,1),[a*b-1,-a*a,Poly()])):
        assert all(t.v>=1 for t in x.values())
    cols=[columns(E0,E,Uc,Uc),columns(E0,E0,U,Uc),columns(E,Ec,U,Uc),columns(E,E,W,W)]
    assert cols[3]==[0,-576,1152]
    targets=[rows[i]['ms']-rows[i]['delta'] for i in [4,17,18]]
    fit=Matrix([cols[j] for j in [0,1,3]]).inv()*Matrix([[z] for z in [*targets[:2],tilt['projected']]])
    assert (Matrix(cols)*fit).tolist()==[[v] for v in [*targets,tilt['projected']]]
    middle=(tilt['ms']-cols[3][2]*fit[2,0])/cols[3][1]
    wrong=(tilt['Iprime']/8-tilt['H'])/4
    assert wrong!=tilt['ms'] and tilt['projected']==Q(9,8)*tilt['sym']
    show(id='STF',columns=cols,fit=[fit[i,0] for i in idx],kept=middle,wrong_weight=wrong)
