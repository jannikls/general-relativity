if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
# Arb certificate, m=0, whole triangle.  First-order Taylor models in 3 box variables, 2-jets in l=ln x.
# D=1-Q^2, kh=(1-a^2-Q^2)/D.  Regions: I x in[0,8];(x,D,kh)  II eta=1/x in[0,1/8],X=Dx in[0,8],kh  IIIa zeta=1/X,D,Y=kh X in[0,4]  IIIb v=1/Y in[0,1/4],D,kh
import sys, time
from flint import arb, ctx, fmpq
ctx.prec=64
UN=arb(0,1); Z0=arb(0)
def ab(z): return z.abs_upper()
class TM:
    __slots__=("c","g","r","d")
    def __init__(s,c,g=(Z0,Z0,Z0),r=Z0): s.c=c; s.g=g; s.r=r; s.d=None
    def dev(a):
        if a.d is None: a.d=UN*(ab(a.g[0])+ab(a.g[1])+ab(a.g[2]))+a.r
        return a.d
    def rng(a): return a.c+a.dev()
    def __add__(a,b):
        if isinstance(b,J): return NotImplemented
        if not isinstance(b,TM): return TM(a.c+b,a.g,a.r)
        return TM(a.c+b.c,(a.g[0]+b.g[0],a.g[1]+b.g[1],a.g[2]+b.g[2]),a.r+b.r)
    __radd__=__add__
    def __neg__(a): return TM(-a.c,(-a.g[0],-a.g[1],-a.g[2]),-a.r)
    def __sub__(a,b): return NotImplemented if isinstance(b,J) else a+(-b)
    def __rsub__(a,b): return (-a)+b
    def __mul__(a,b):
        if isinstance(b,J): return NotImplemented
        if not isinstance(b,TM): return TM(a.c*b,(a.g[0]*b,a.g[1]*b,a.g[2]*b),a.r*b)
        c,e=a.c,b.c; g,h=a.g,b.g
        return TM(c*e,(c*h[0]+g[0]*e,c*h[1]+g[1]*e,c*h[2]+g[2]*e),c*b.r+a.r*e+a.dev()*b.dev())
    __rmul__=__mul__
    def inv(a):
        i=1/a.c; i2=-i*i; d=a.dev(); return TM(i,(a.g[0]*i2,a.g[1]*i2,a.g[2]*i2),a.r*i2-d*d*i2/a.rng())
    def sqrt(a):
        q=a.c.sqrt(); i=1/(2*q); d=a.dev(); w=q+a.rng().sqrt(); return TM(q,(a.g[0]*i,a.g[1]*i,a.g[2]*i),a.r*i-d*d*i/(w*w))
def lo(a): return a.c-ab(a.g[0])-ab(a.g[1])-ab(a.g[2])-ab(a.r)
def hi(a): return -lo(-a)
ONE=TM(arb(1)); ZERO=TM(Z0)
# jets: [q, q_l, q_ll] (derivatives, not Taylor coefficients)
class J:
    __slots__=("v",)
    def __init__(s,*v): s.v=v
    def __add__(a,b):
        if not isinstance(b,J): return J(a.v[0]+b,a.v[1],a.v[2])
        return J(a.v[0]+b.v[0],a.v[1]+b.v[1],a.v[2]+b.v[2])
    __radd__=__add__
    def __neg__(a): return J(-a.v[0],-a.v[1],-a.v[2])
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return (-a)+b
    def __mul__(a,b):
        if not isinstance(b,J): return J(a.v[0]*b,a.v[1]*b,a.v[2]*b)
        p,q=a.v,b.v; return J(p[0]*q[0],p[0]*q[1]+p[1]*q[0],p[0]*q[2]+2*(p[1]*q[1])+p[2]*q[0])
    __rmul__=__mul__
    def inv(a):
        i=a.v[0].inv(); t=a.v[1]*i; u=a.v[2]*i; return J(i,-(i*t),i*(2*(t*t)-u))
    def d(a): return J(a.v[1],a.v[2],ZERO)      # derivative jet, last slot unused
def mon(z,k):                                    # z ~ e^{k l}
    return J(z,z*k,z*(k*k))
def x0tm(D,kh):
    # H = kh D X^2 (X+1) + (1+D) X^2 - 4 = 0, H_X>0
    Dc,kc=D.c,kh.c; X=arb(1.5)
    for _ in range(40):
        H=kc*Dc*X*X*(X+1)+(1+Dc)*X*X-4; HX=kc*Dc*(3*X*X+2*X)+2*(1+Dc)*X; X=(X-H/HX).mid()
    HX=kc*Dc*(3*X*X+2*X)+2*(1+Dc)*X; hD=-(kc*X*X*(X+1)+X*X)/HX; hk=-(Dc*X*X*(X+1))/HX
    T=TM(X,tuple(hD*D.g[i]+hk*kh.g[i] for i in range(3)),(hD*D.r+hk*kh.r))
    kD=kh*D; T2=T*T; res=(kD*T2*(T+1)+(1+D)*T2-4).rng()
    Xr=arb(1.5,0.501); kr=kD.rng(); HXr=kr*(3*Xr*Xr+2*Xr)+2*(1+D.rng())*Xr      # kr>=0 up to rounding; x0 in [1,2]
    if not bool(HXr>0): raise ZeroDivisionError
    return TM(T.c,T.g,T.r-res/HXr)
K=arb(2)/5
def core(reg,z):
    """returns g0, gz, (fac), ma, mg, nh, q : TMs. g1=Z*fac*gz ; mu_a=Z^2*ma ; mu_g=Z^2*fac^2*mg"""
    if reg=="I":
        e=1; x=mon(z[0],1); D,kh=z[1],z[2]; X0=x0tm(D,kh); q=1-D
        Dx=x*D; Ti=(Dx+2).inv(); yi=(x+2).inv(); kap=kh*D
        Ri=(x*x*kap+x*(2*(1+D))+4).inv(); rho=(x*(2*kap)+2*(1+D))*Ri; u=yi
        pi=(x+X0).inv(); Z=(x-X0)*pi; Zl=pi*pi*(2*X0)
        W=(x-X0)*Z*D; Gd=(W+2).inv(); amp=q*(1-kh); G=Gd*amp; gb=(x+3*X0)*pi*Gd*Gd*(-(amp*D)); Gl=Z*gb     # G_l=x*Gl, gb=Gl/Z
        fac=D; p=(x*x*x*(2*D*D)+x*x*(7*D)+x*((3-D)*(3-D))-4*D)*yi*Ti*Ti; xe=x
    else:
        e=0; xe=None
        if reg=="II": eta=mon(z[0],-1); X=mon(z[1],1); kh=z[2]; D=z[0]*z[1]; Y=X*kh
        if reg=="IIIa": ze=mon(z[0],-1); D=z[1]; Y=mon(z[2],1); kh=z[0]*z[2]; eta=ze*D
        if reg=="IIIb": vv=mon(z[0],-1); D=z[1]; kh=z[2]; ze=vv*kh; eta=ze*D
        q=1-D; X0=x0tm(D,kh); amp=q*(1-kh); oD=2*(1+D)
        u=(eta*arb(2)+1).inv()
        if reg=="IIIb": rho=(vv*oD+2)*(vv*oD+eta*vv*arb(4)+1).inv()
        else: rho=(Y*arb(2)+oD)*(Y+oD+eta*arb(4)).inv()
        ex=eta*X0; pi=(ex+1).inv(); Z=(1-ex)*pi; Zl=ex*pi*pi*arb(2); r3=(ex*arb(3)+1)*pi
        if reg=="II":
            Ti=(X+2).inv(); Gd=(X*(1-ex)*Z+2).inv(); G=Gd*amp; gb=X*r3*Gd*Gd*(-amp); fac=z[1]
            p=(X*X*arb(2)+X*arb(7)+(3-D)*(3-D)-eta*(4*D))*u*Ti*Ti
        else:
            Ti=ze*(ze*arb(2)+1).inv(); wi=(ze*arb(2)+(1-ex)*Z).inv(); G=ze*wi*amp; gb=ze*r3*wi*wi*(-amp); fac=ONE
            t2=(ze*arb(2)+1).inv(); p=(ze*arb(7)+ze*ze*((3-D)*(3-D))-eta*ze*ze*(4*D)+2)*u*t2*t2
        Gl=Z*gb
    mul=(lambda a: xe*a) if e else (lambda a: a)
    dl=(lambda a: a.d()+a) if e else (lambda a: a.d())
    s9=(9+16*q).sqrt(); eh=8*(3+s9).inv(); nh=arb(3)/2+q*eh*arb(0.5); G0=amp*arb(0.5)
    n=u*arb(0.5)+rho*arb(0.25)
    v=dl(n)+mul(n*n)-mul(rho*n)*arb(0.5)+u*(2-Ti*(q*eh)+p)
    ph=Z*K+1; b1=(G0-G)+1; fh=ph*b1; f=Z*fh
    fl=Zl*(Z*(2*K)+1)*b1-Z*ph*Gl
    g=fl+f*Gl
    w=dl(g)-mul(rho*g)*arb(0.5)
    # only value slots needed below
    def L(a): return a.v[1]+a.v[0] if e else a.v[1]
    xv=xe.v[0] if e else ONE
    R0,F0,FH,GL=rho.v[0],f.v[0],fh.v[0],Gl.v[0]
    g0=F0*((R0+GL)*v.v[0]*xv-L(v))-0.5*L(w)+0.5*(xv*R0*w.v[0])
    eps=eh*eh*(eh+4).inv()
    if reg=="I": b=u*(x*eh+2*eps)*Ti
    elif reg=="II": b=u*(eta*(2*eps)+eh)*Ti
    else: b=u*(ze*(2*D*eps)+eh)*t2
    if reg=="II":  # b tilde = X*b : derivative of the product
        bl=b.v[1]+b.v[0]
    else: bl=L(b)
    gz=FH*((R0+GL)*b.v[0]*xv-bl)
    if reg=="I":
        xx=z[0]; X02=X0*X0; A1=(xx+X0)*(2*kap*xx*xx*X02+8*(xx+X0))*X02.inv()*yi.v[0]*Ri.v[0]
        ma=FH*u.v[0]*(A1+xx*gb.v[0])
        mg=FH*(kap*xx*xx+2*(1+D)*xx+4)*(xx+3*X0)*pi.v[0]*Gd.v[0]*Gd.v[0]*arb(0.25)
    else:
        ma=FH*u.v[0]*((R0-2*eta.v[0]*u.v[0])*Z.v[0].inv()+gb.v[0])
        if reg=="II": mg=FH*(Y.v[0]+oD+4*eta.v[0])*r3.v[0]*Gd.v[0]*Gd.v[0]*arb(0.25)
        else: mg=FH*oD*r3.v[0]*wi.v[0]*wi.v[0]*arb(0.25)
    return g0,gz,fac,ma,mg,nh,q,Z.v[0]
LB=[None]
def pos(a): return bool(lo(a)>0)
def test(reg,box):
    z=[TM((l+h)/2,tuple((h-l)/2 if i==j else Z0 for j in range(3))) for i,(l,h) in enumerate(box)]
    try: g0,gz,fac,ma,mg,nh,q,Z=core(reg,z)
    except ZeroDivisionError: return False
    if not (pos(ma) and pos(mg)): return False
    gt=Z*fac*gz; gn=gt*nh; qp=lo(q)
    gz2=gz*gz*arb(0.25)
    ta=q*fac*fac*gz2*ma.inv(); tg=q*gz2*mg.inv()
    # sign of g-tilde known?
    P=bool(lo(gt)>=0); N=bool(hi(gt)<=0)
    aabs=ab(gt.rng())*nh.rng()
    okL3a=okL3g=None
    LB[0]=None
    def rec(v):
        v=v.lower(); LB[0]=v if (LB[0] is None or bool(v<LB[0])) else LB[0]
    for sg in (1,-1):
        if (sg==1 and P) or (sg==-1 and N):
            if not pos(g0+sg*gn): return False
            rec(lo(g0+sg*gn)); continue
        kn=(sg==1 and N) or (sg==-1 and P)          # sg*g = -|g|
        base=g0+sg*gn if kn else g0-aabs             # g0-|g|nu0
        if not pos(base):
            basep=False
        else: basep=True
        for (t,mu) in ((tg,Z*Z*fac*fac*mg),(ta,Z*Z*ma)):
            if basep and pos(base-t):
                rec(lo(base-t)); continue
            if basep and bool(ab(gt.rng())*hi(q)<=2*lo(nh)*lo(mu)):
                rec(lo(base)); continue
            if bool(qp>0) and pos(g0-t-mu*nh*nh*q.inv()):
                rec(lo(g0-t-mu*nh*nh*q.inv())); continue
            return False
    return True
A=arb
REG={"I":[(0,8),(0,1),(0,1)],"II":[(0,fmpq(1,8)),(0,8),(0,1)],"IIIa":[(0,fmpq(1,8)),(0,1),(0,4)],"IIIb":[(0,fmpq(1,4)),(0,1),(0,1)]}
def outside(reg,b):
    if reg=="IIIa": return b[0][0]*b[2][0]>1          # kh=zeta*Y<=1
    if reg=="IIIb": return b[0][0]*b[2][0]>fmpq(1,8)  # zeta<=1/8
    return False
def work(a):
    reg,b0,mx=a; mn=1e9; st=[(b0,0)]; n=k=o=0; md=0; F=[]
    W0=[(fmpq(h)-fmpq(l)) for l,h in REG[reg]]
    while st:
        b,dep=st.pop();
        if outside(reg,b): o+=1; continue
        n+=1; md=max(md,dep)
        if test(reg,[(arb(l),arb(h)) for l,h in b]):
            k+=1; mn=min(mn,float(LB[0])*(1-1e-12)); continue
        if dep>=mx: F.append([(float(l.p)/float(l.q),float(h.p)/float(h.q)) for l,h in b]);
        if len(F)>2: break
        if dep>=mx: continue
        w=[(h-l)/W0[i] for i,(l,h) in enumerate(b)]
        if reg=="I": w[0]=w[0]*2
        i=max(range(3),key=lambda j:w[j]); l,h=b[i]; m=(l+h)/2
        for c in ((l,m),(m,h)): bb=list(b); bb[i]=c; st.append((bb,dep+1))
    return reg,n,k,o,md,F,mn
if __name__=="__main__":
    from multiprocessing import Pool
    regs=sys.argv[1].split(","); npr=int(sys.argv[2]); mx=int(sys.argv[3]); N=int(sys.argv[4]) if len(sys.argv)>4 else 4
    jobs=[]
    for r in regs:
        R=[(fmpq(l),fmpq(h)) for l,h in REG[r]]
        cut=[[l+(h-l)*fmpq(i,N) for i in range(N+1)] for l,h in R]
        for i in range(N):
            for j in range(N):
                for k in range(N): jobs.append((r,[(cut[0][i],cut[0][i+1]),(cut[1][j],cut[1][j+1]),(cut[2][k],cut[2][k+1])],mx))
    t0=time.time(); tot={r:[0,0,0,0,[],1e9] for r in regs}
    with Pool(npr) as P:
        for reg,n,k,o,md,F,mn in P.imap_unordered(work,jobs):
            t=tot[reg]; t[0]+=n;t[1]+=k;t[2]+=o;t[3]=max(t[3],md);t[4]+=F;t[5]=min(t[5],mn)
    for r in regs: t=tot[r]; print("region %-4s boxes %d certified %d outside %d maxdepth %d FAILED %d certified min %.4g"%(r,t[0],t[1],t[2],t[3],len(t[4]),t[5]),t[4][:3])
    print("%.1fs"%(time.time()-t0))
