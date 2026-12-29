"""Numerical tests for the original, exchanged and angular equations.

The published benchmarks are the lower-overtone example in Konoplya and
Zhidenko (hep-th/0402080, Sec. 3) and the continued-fraction column of
Tattersall (arXiv:1808.10758, Eq. 18 and Table I). Root seeds for these
and the additional cases merely pick branches. No interval claims.
"""
from mpmath import mp, mpf, mpc, sqrt, findroot
from math import comb as binomial
if not __debug__: raise SystemExit('optimization prohibited')
mp.dps = 34
def padd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def pmul(a,b):
    r=[mpc(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def pscale(a,k): return [k*x for x in a]
def pder(a): return [i*a[i] for i in range(1,len(a))] or [mpc(0)]
def pshift(a,r0,sign=1):
    # coefficients of a(r0 + sign*s) in s
    out=[mpc(0)]*len(a)
    for n,an in enumerate(a):
        for k in range(n+1):
            out[k]+=an*binomial(n,k)*r0**(n-k)*sign**k
    return out
def frob(p2,p1,p0,rho,N):
    # p2 g'' + p1 g' + p0 g = 0 in local variable s, p2=O(s^2), p1=O(s); g = s^rho sum c_n s^n
    g=lambda p,k: p[k] if 0<=k<len(p) else mpc(0)
    ind=lambda e: g(p2,2)*e*(e-1)+g(p1,1)*e+g(p0,0)
    if abs(ind(rho))>=mpf('1e-22'): raise ArithmeticError('indicial equation')
    # For shift k = n-j, P_k(j) = a_k (rho+j)(rho+j-1) + b_k (rho+j) + c_k.
    shifts = range(1, max(len(p2)-2, len(p1)-1, len(p0)))
    row = []
    for k in shifts:
        a,b,d = g(p2,k+2),g(p1,k+1),g(p0,k)
        if a or b or d:
            row.append((k,a,(2*rho-1)*a+b,rho*(rho-1)*a+rho*b+d))
    c=[mpc(1)]
    for n in range(1,N):
        total = mpc(0)
        for k,a,b,d in row:
            j = n-k
            if j < 0: break
            total += c[j]*((a*j+b)*j+d)
        c.append(-total/ind(rho+n))
    return c
def evalser(c,rho,s):
    f=mpc(0);df=mpc(0)
    for cn in reversed(c):
        df=df*s+f
        f=f*s+cn
    return s**rho*f, s**(rho-1)*(rho*f+s*df)
class Geo:
    def __init__(s,x,c):
        x=mpf(x);c=mpf(c);s.x=x;s.c=c;d=1+x+c;s.d=d
        D0=x*x+1+c*c+x+x*c+c;W=(D0+sqrt(D0*D0+4*x*c*d))/2;s.W=W
        s.aa=x*c*d/W;s.a=sqrt(s.aa);s.M=(1+x)*(x+c)*(1+c)/(2*W);s.al=s.aa/W;s.X=1+s.al;s.b=1-s.al
        s.N=(c+d)*(1-x);s.delta=(x+d)*(c-1)/s.N;s.Z=1+s.delta
        s.cal=4*(1+x)**2+(2*c*c+2*c*x+2*c+x*x+1)/4
        # D(r) polynomial coefficients (ascending)
        s.Dp=[mpc(v) for v in [s.aa, -2*s.M, 1-s.al, 0, -1/W]]
        Dpr=lambda r: sum(k*s.Dp[k].real*r**(k-1) for k in range(1,5))
        s.Dpr=Dpr
        aj=lambda j:(j*j+s.aa)/Dpr(j); bj=lambda j:s.a*s.X/Dpr(j)
        s.a1,s.ax,s.ac,s.af=aj(1),aj(x),aj(c),aj(-d); s.b1,s.bx,s.bc,s.bf=bj(1),bj(x),bj(c),bj(-d)
        s.dm=s.a1+s.ax; s.dp=-s.ac-s.ax; s.ds=s.dm+s.dp
        s.lo=2*s.a*s.X/(c*d-x+2*s.aa); s.hi=2*s.a*s.X/(d-x*c+2*s.aa)
def W_orig(g,om,p,K,spin,N=260,rm=None):
    rm = rm if rm is not None else (1+g.c)/2 if (g.c-1)<mpf('1.4')*(1-g.x) else 1+mpf('0.6')*(1-g.x)
    D=g.Dp; Dd=pder(D); Ddd=pder(Dd)
    q=[mpc(g.aa*om-g.a*g.X*p),mpc(0),mpc(om)]; qd=pder(q)
    T=padd(pscale(q,1j),pscale(Dd,mpf(spin)/2))
    L=K+3*g.b
    p0=padd(pscale(pmul(T,T),-1), pmul(D, padd(padd(pscale(qd,2j*spin),pscale(Ddd,mpf(3)/2)),[-L])))
    p2=pmul(D,D); p1=pmul(D,Dd)
    Y=1j*(q[0]+q[2])/g.Dpr(1); H=1j*(q[0]+q[2]*g.c**2)/g.Dpr(g.c)
    # left: r=1+s
    cL=frob(pshift(p2,1),pshift(p1,1),pshift(p0,1),-Y-mpf(spin)/2,N)
    fL,dfL=evalser(cL,-Y-mpf(spin)/2,rm-1)
    # right: r=c-s : f'=-g', f''=g''
    cR=frob(pshift(p2,g.c,-1),pscale(pshift(p1,g.c,-1),-1),pshift(p0,g.c,-1),H+mpf(spin)/2,N)
    fR,dgR=evalser(cR,H+mpf(spin)/2,g.c-rm); dfR=-dgR
    Dm=sum(D[k]*rm**k for k in range(5))
    return Dm*(fL*dfR-dfL*fR)
def W_ex(g,om,p,K,N=260):
    A=g.dm*(om-p*g.lo); B1=g.dp*(om-p*g.hi)
    F=mpf(1)/4+((g.ax+g.af)*om-(g.bx+g.bf)*p)**2
    R=(g.cal+g.W*K)/g.N; L2=15*g.Z/4; de=g.delta
    P=[mpc(0),mpc(1),mpc(-1)]; z=[mpc(1),mpc(de)]; z2=pmul(z,z)
    p2=pmul(pmul(P,P),z2); p1=pmul(pmul(P,pder(P)),z2)
    p0=padd(padd(pscale(pmul([mpc(1),mpc(-1)],z2),A*A),pscale(pmul([mpc(0),mpc(1)],z2),B1*B1)),
            pscale(padd(padd(pscale(pmul(P,z2),F),pscale(pmul(P,z),R)),pscale(pmul(P,[mpc(0),mpc(1)]),L2*de)),-1))
    cL=frob(p2,p1,p0,-1j*A,N); tm=min(mpf(1)/2,mpf('0.76')/de)
    fL,dfL=evalser(cL,-1j*A,tm)
    cR=frob(pshift(p2,1,-1),pscale(pshift(p1,1,-1),-1),pshift(p0,1,-1),-1j*B1,N)
    fR,dgR=evalser(cR,-1j*B1,1-tm); dfR=-dgR
    return tm*(1-tm)*(fL*dfR-dfL*fR)
def W_ang(g, om, m, K, spin=-2, N=220):
    al=g.al; a=g.a; X=g.X
    B=[mpc(1),mpc(0),mpc(al-1),mpc(0),mpc(-al)]        # (1-u^2)(1+al u^2)
    Bd=pder(B); Bdd=pder(Bd)
    U=[mpc(a*om-X*m),mpc(0),mpc(-a*om)]; Ud=pder(U)
    T=padd(U,pscale(Bd,mpf(spin)/2)); L=K+3*g.b
    p0=padd(pscale(pmul(T,T),-1), pmul(B, padd(padd(pscale(Ud,2*spin),pscale(Bdd,mpf(3)/2)),[L])))
    p2=pmul(B,B); p1=pmul(B,Bd)
    rp=abs(mpf(m+spin))/2; rm_=abs(mpf(m-spin))/2
    cP=frob(pshift(p2,1,-1),pscale(pshift(p1,1,-1),-1),pshift(p0,1,-1),rp,N)     # u = 1 - s
    cM=frob(pshift(p2,-1,1),pshift(p1,-1,1),pshift(p0,-1,1),rm_,N)             # u = -1 + s
    fP,dgP=evalser(cP,rp,mpf(1)); dfP=-dgP
    fM,dfM=evalser(cM,rm_,mpf(1))
    return fP*dfM-dfP*fM

def ratio(f,w):
    v=abs(f(w)/f(w+mpf('0.05')))
    if not mp.isfinite(v) or v>=mpf('1e-10'):
        raise ArithmeticError(mp.nstr(v,12))

    return v


def rounded(z, *target):
    """Compare every decimal printed in the frequency tables before rounding."""
    for x, reference in zip((z.real,z.imag),target):
        places = len(reference.split('.')[1])
        assert abs(x-mpf(reference)) < mpf('0.5')*mpf(10)**(-places), (x,reference)


reported = {
    ('0',0): ('0.3383914276','-0.0817564455'),
    ('0.0001',2): ('2.41853010','-0.59436993'),
    ('0.0001',-2): ('2.41628758','-0.59440058'),
    ('0.05',2): ('3.11981014','-0.58249743'),
    ('0.1',2): ('4.54507097','-0.51273985'),
}


def experiment(spin,rot,seed,kseed=None,x0=None,c0=None,m=2):
    a=mpf(rot)
    M=mpf('0.1205')
    if a:
        x,c=findroot(lambda x,c:(3*Geo(x,c).M**2/Geo(x,c).W-3*M*M,Geo(x,c).a/Geo(x,c).M-a/M),(mpf(x0),mpf(c0)))
        g=Geo(x,c)
        scale=sqrt(g.W)/g.X
    else:
        c=findroot(lambda c:3*Geo(0,c).M**2/Geo(0,c).W-mpf('0.02'),mpf('5.5'))
        g=Geo(0,c)
        scale=g.M
        m=0
    w0=mpc(*seed)/scale
    R=lambda w,k:W_orig(g,w,m,k,spin,N=310)
    A=lambda w,k:W_ang(g,w,m,k,spin=spin,N=120)
    ratios=[]
    if a:
        w,k=findroot(lambda w,k:(R(w,k),A(w,k)),(w0,mpc(*kseed)),tol=mpf('1e-22'))
        ratios.append(ratio(lambda j:A(w,j),k))
    else:
        k=mpc(2)
        w=findroot(lambda w:R(w,k),(w0,w0+mpf('0.005')),tol=mpf('1e-22'))
    ratios.append(ratio(lambda z:R(z,k),w))
    if abs(w*scale-mpc(*seed))>mpf('0.002'):
        raise ArithmeticError("wrong branch")
    if a:
        ratios.append(ratio(lambda z:W_ex(g,z,m,k,N=310),w))
    print("QNM s",spin,"m",m,"a",rot,"frequency",mp.nstr(w*scale,16),
          "max ratio",mp.nstr(max(ratios),6),flush=True)
    rounded(w*scale,*reported[rot,m])
    return w*scale


def exchange():
    # Keep K = L - 3(1-alpha) fixed. Use independent root searches with
    # different starting pairs on one branch for each geometry.
    for x,c,re,im in [('0.25','2','1.076','-0.24'),('0.6','1.8','1.085','-0.15')]:
        g=Geo(x,c)
        k=mpc(6)
        center=mpc(re,im)
        roots=[]
        ratios=[]
        for i,spin in enumerate((-2,2,0)):
            if spin:
                f=lambda w:W_orig(g,w,2,k,spin,N=200)
            else:
                f=lambda w:W_ex(g,w,2,k,N=220)
            a=center+mpf('0.0001')*(i+1)
            w=findroot(f,(a,a-mpf('0.001')),tol=mpf('1e-25'))
            assert abs(w-center)<mpf('0.002')
            roots.append(w)
            ratios.append(ratio(f,w))
            print("exchange",x,c,"a/M",mp.nstr(g.a/g.M,10),"s" if spin else "switched",
                  spin if spin else "",mp.nstr(w,28),"ratio",mp.nstr(ratios[-1],6),flush=True)
        for z in roots[:2]:
            ratios.append(ratio(f,z))
        gap=max(abs(z-w) for z in roots for w in roots)
        print("root diameter",mp.nstr(gap,8),"max ratio",mp.nstr(max(ratios),8),flush=True)
        if x == '0.25':
            rounded(g.a/g.M,'0.85546')
            target = ('1.0755796541','-0.2398240823')
            assert gap < mpf('3e-33')
        else:
            assert g.a/g.M > 1
            rounded(g.a/g.M,'1.03990')
            target = ('1.0846709232','-0.1499939612')
            assert gap < mpf('7e-27')
        for z in roots:
            rounded(z,*target)


def main():
    exchange()
    for spin in (-2,2):
        omega=experiment(spin,'0',('0.338','-0.082'))
        error=abs(omega-mpc('0.33839143','-0.08175645'))
        print("Konoplya-Zhidenko difference",mp.nstr(error,8),flush=True)
        assert error<mpf('1e-8')
    args=('1.99839','0.00040'),'0.00000016','3.2746'
    plus=experiment(-2,'0.0001',('2.418','-0.594'),*args)
    minus=experiment(-2,'0.0001',('2.416','-0.594'),*args,m=-2)
    slope=(plus-minus)*mpf('0.1205')/(4*mpf('0.0001'))
    error=abs(slope-mpc('0.67564','0.0092'))
    print("slope",mp.nstr(slope,14),"Tattersall Table I difference",mp.nstr(error,7),flush=True)
    assert error<mpf('1e-4')
    rounded(slope,'0.67555745','0.00923355')
    for rot,seed,kseed,x,c,ref in [
        ('0.05',('3.12','-0.582'),('0.99721','0.19247'),'0.04407','3.4341',('3.11981','-0.58250')),
        ('0.1',('4.545','-0.513'),('-0.87973','0.33514'),'0.26288','4.2083',('4.54507','-0.51274'))]:
        omega=experiment(-2,rot,seed,kseed,x,c)
        assert abs(omega-mpc(*ref))<mpf('6e-6')
    print("PASS numerical exchange and QNM anchors")


if __name__ == '__main__':
    main()
