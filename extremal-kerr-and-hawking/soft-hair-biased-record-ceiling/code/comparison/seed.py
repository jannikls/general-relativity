"""Arb certificate for C_{1/3} <= E0 + log(Z)/a^2 + lam   (python-flint).
Usage: seed.py seed.json [prec] [target]"""
import sys, json, time
from math import floor, ceil
from flint import arb, acb, ctx, fmpq
T0=time.time()
P=json.load(open(sys.argv[1])); ctx.prec=int(sys.argv[2]) if len(sys.argv)>2 else 128
target=arb(sys.argv[3]) if len(sys.argv)>3 else None
def Q(s): return arb(fmpq(int(s.split('.')[0]+s.split('.')[1]),10**len(s.split('.')[1])))
a,c,t0,m0,b,sg,bb,X0,th,q1,q2,om,vr,rr=[Q(P[k]) for k in "a sinf t0 m0 b sg bb X0 th q1 q2 om vr rr".split()]
pfs=[Q(x) for x in P["pf"]]; comps=[(Q(e),Q(r)) for e,r in P["wend"]]   # K_upper = sum e_i (1-|x|/r_i)_+^2
pi=arb.pi(); half=arb(1)/2
assert all(r<a for e,r in comps) and X0>1 and X0<2 and th>1 and vr<1
def up(x): return arb(x.upper())
def lo(x): return arb(x.lower())
TOL=arb(2)**-34
def quad(f,x0,x1,n=1):
    s=acb(0); x0=arb(x0); x1=arb(x1)
    for i in range(n): s+=acb.integral(f,acb(x0+(x1-x0)*i/n),acb(x0+(x1-x0)*(i+1)/n),rel_tol=TOL,abs_tol=TOL)
    s=s.real; assert s.is_finite(); return s
# ---- reference spectrum and kernel weight, u = multiplicity coordinate
def Ss(u): return m0*(1+(c-1)*u/(u+t0))
def parts(u,an):
    y=pi*u/(2*(Ss(u)).sqrt(analytic=an)); r=(1+y*y).sqrt(analytic=an); return y,r
def w(u,an):
    y,r=parts(u,an); return (y+r).log(analytic=an)/(2*Ss(u)*y*r)
def f0(u,an):
    y,r=parts(u,an); n=1/(2*y*(r+y))
    return (1+n).log(analytic=an)+n*n/(1+2*n)*(1+1/n).log(analytic=an)
def lg(f): return lambda l,an: f(l.exp(),an)*l.exp()
E0=quad(lg(f0),-28,24,26)
Smax=m0*c
e1=arb(-28).exp(); E0+=arb(0).union(up(e1*(4+(1+Smax.sqrt()/(pi*e1)).log()))); E0+=arb(0).union(up(2*Smax/(pi*pi*arb(24).exp())))
# ---- Wendland transform  Phi(q)=2 pi int_0^1 (1-r)^2 r J0(qr) dr
NT=44
cf=[]; g=arb(1)
for n in range(NT):
    if n: g=g/(n*n)
    cf.append((-1)**n*g*2/(arb(2*n+2)*(2*n+3)*(2*n+4))*2*pi)
def Phi(z):  # z=q^2
    q=z/4; s=acb(0) if isinstance(z,acb) else arb(0)
    for n in range(NT-1,-1,-1): s=s*q+cf[n]
    m=up(abs(q)); assert m/(NT*NT)<half
    t=arb(1)
    for n in range(1,NT+1): t=t*m/(n*n)
    e=up(7*t); rad=arb(0,e)
    return s+(acb(rad,rad) if isinstance(z,acb) else rad)
fp=4*pi
def ratio(u,an=False): # K_upper^ / w
    k2=fp*u; s=0
    for e,r in comps: s=s+e*r*r*Phi(k2*r*r)
    return s/w(u,an)
def ratior(u):
    r=ratio(acb(u)); return r.real
# crossing bracket by bisection
lo_,hi_=1.0,2000.0
g_=lambda x: float(ratior(arb(x)).mid())
x=20.0
while g_(x)<1: x*=1.05
lo_,hi_=x/1.05,x
for _ in range(40):
    m=(lo_+hi_)/2
    if g_(m)<1: lo_=m
    else: hi_=m
tm=arb(lo_*(1-1e-9)); tp=arb(hi_*(1+1e-9))
def boxes(pred,x0,x1,d=0):
    st=[(x0,x1,0)]; n=0
    while st:
        p,q,d=st.pop(); n+=1; bx=arb(p).union(arb(q))
        if not pred(bx):
            assert d<40,(p,q); m=(p+q)/2; st+=[(p,m,d+1),(m,q,d+1)]
    return n
# monotone-friendly enclosure: evaluate with derivative-free boxes
nb1=boxes(lambda u: ratior(u)<1, 1e-9, float(tm)*(1-1e-3))
from flint import acb_series
def ratser(u):
    X=acb_series([acb(u),1],2);
    y2=X; S=m0*(1+(c-1)*(X/(X+acb(t0)))); y=(X*acb(pi)/2)/S.sqrt(); r=(1+y*y).sqrt()
    W=(y+r).log()/(2*S*y*r); K=acb_series([0],2)
    for e,rr0 in comps:
        z=X*acb(fp*rr0*rr0)/4; s=acb_series([0],2)
        for n in range(NT-1,-1,-1): s=s*z+acb(cf[n])
        s=s+acb_series([acb(arb(0,1e-20),0),acb(arb(0,1e-18),0)],2)  # far larger than tail (checked below)
        K=K+acb(e*rr0*rr0)*s
    return (K/W)
def dpos(u):
    s=ratser(u); return s[1].real>0
zmax=up(fp*tp*comps[0][1]**2)/2
tail=arb(1)
for n in range(1,NT): tail=tail*zmax/(n*n)
assert tail*7*NT*2<arb("1e-20")
nb2=boxes(dpos,float(tm)*(1-1.1e-3),float(tp)*(1+1.1e-3))
assert ratior(tm)<1 and ratior(tp)>1
# beyond tp: q^3 Phi = 4 pi (int_0^q J0 - 2 J1); check K^>=w on boxes to kmax, then analytic tail
def J0int(q):
    return (acb(q)*acb.hypgeom(acb(-q*q/4),[acb(half)],[acb(1),acb(3)/2])).real
def Psi(q):
    old=ctx.prec; ctx.prec=max(old,64+int(3*float(q)))
    qm=arb(q.mid()); v=J0int(qm)-2*acb(qm).bessel_j(acb(1)).real+arb(0,up(3*abs(q-qm)))
    ctx.prec=old; return v
def wup(u): return w(acb(u),False).real
def tailpred(u):
    k=(fp*u).sqrt(); s=arb(0)
    for e,r in comps: s+=e/r*Psi(k*r)
    return fp*s/k**3>wup(u)
def boxes_mv(x0,x1):  # geometric boxes with midpoint+Lipschitz for Psi (|Psi'|=|J0-2J1'|<=3)
    u=x0; n=0
    while u<x1:
        h=u*2e-3; ok=False
        while not ok:
            m=arb(u+h/2); km=(fp*m).sqrt(); bx=arb(u).union(arb(u+h)); k=(fp*bx).sqrt(); s=arb(0)
            for e,r in comps:
                q=k*r; s+=e/r*(Psi(km*r)+arb(0,up(3*(q-km*r).__abs__())))
            ok=bool(fp*s/k**3>wup(bx)); n+=1
            if not ok: h/=2; assert h>u*1e-7,u
        u+=h
    return n
rmin=min(comps,key=lambda z: float(z[1]))[1]
qT=arb(80); uT=(qT/rmin)**2/fp
nb3=boxes_mv(float(tp)*(1+1e-3),float(uT)*1.001)
# analytic: |J1(q)|<=1.331/sqrt q (Olenko) => Psi>=1-6.655/sqrt q >= .667 for q>=400 ; w<=2 log(2 y+1)/(pi u)^2*... with y=pi u/(2 sqrt S)
sq=sum((e/r for e,r in comps),arb(0)); kT=(fp*uT).sqrt()
y=pi*uT/(2*m0.sqrt())
assert fp*sq*(1-arb("6.655")/qT.sqrt())*kT > (fp**2)*2*(2*y+1).log()/(pi*pi)*arb("1.0")   # uses w k^4 <= 16 *2 log(2y+1), log/k decreasing
print('filter ok',nb1,nb2,nb3,round(time.time()-T0,1),flush=True)
# ---- A = 1 - sqrt(ratio) on (0,tm), in [0,del] on [tm,tp], 0 beyond
def Af(u,an): return 1-ratio(u,an).sqrt(analytic=an)
NTH=24
ths=[(arb(2*i+1)/(4*NTH))*pi for i in range(NTH)]; cs=[(x.cos(),x.sin()) for x in ths]
def kk(u,an): return (fp*u).sqrt(analytic=an)
def ang(u,an,pw):
    h=kk(u,an)*a/2; s=acb(0)
    for co,si in cs: s+=((h*co).sinc()*(h*si).sinc())**pw
    return s/NTH
hm=(fp*tp).sqrt()*a/2
trap=up(2*(2*arb(2).sqrt()*hm*arb(1).sinh()).exp()/((arb(4*NTH)).exp()-1))
u0=arb(-34).exp(); ltm=tm.log(); L0=arb(-34)
wmax=1/(2*m0)
sl=up(tp-tm)*wmax
head=arb(0).union(up(u0*wmax))+arb(0).union(up(sl))
NP=10
IA=quad(lg(lambda u,an: w(u,an)*Af(u,an)**2),L0,ltm,NP)+head
E=quad(lg(lambda u,an: w(u,an)*Af(u,an)**2*ang(u,an,2)),L0,ltm,NP)+head+arb(0,trap*2)
ph0=quad(lg(lambda u,an: w(u,an)*Af(u,an)**2*ang(u,an,1)),L0,ltm,NP)+head+arb(0,trap*2)
blur=fp*sg*sg
W0h=quad(lg(lambda u,an: w(u,an)*Af(u,an)**2*(blur*u).exp()),L0,ltm,NP)+arb(0).union(up(u0*wmax*2))+arb(0).union(up(sl*(blur*tp).exp()))
print('integrals',E.str(12),ph0.str(12),W0h.str(12),round(time.time()-T0,1),flush=True)
# W radial kernel decreasing on [0, sqrt2 a]
kc=(fp*tp).sqrt(); r1=arb("3.83")/kc; rE=arb(2).sqrt()*a
def dW(r): return quad(lambda u,an: w(u,an)*Af(u,an)**2*kk(u,an)*(kk(u,an)*r).bessel_j(acb(1)),arb("1e-12"),tm,6)-arb(0).union(up(arb("1e-11")))+arb(0,up(sl*kc))
Lip=up(quad(lambda u,an: w(u,an)*Af(u,an)**2*fp*u,arb("1e-12"),tm,6)+sl*kc*kc+arb("1e-11"))
r=float(r1)*.999; n4=0; mind=None
while r<float(rE)*1.0001:
    v=dW(arb(r)); assert v>0,r
    r+=1.98*float(lo(v)/Lip);
    n4+=1; mind=min(mind,float(v)) if mind else float(v)
r=float(r1)*.999; n5=0
while r<float(rE)*1.0001:
    v=dW(arb(r)); st=.99*float(lo(v)/Lip); assert st>1e-5; r+=st; n5+=1
print('W decreasing',n5,round(time.time()-T0,1),flush=True)
# ---- edge entropy 1d
s2=arb(2).sqrt()
def psi1(y): return ((y+a/2)/(sg*s2)).erf()/2-((y-a/2)/(sg*s2)).erf()/2
# for y>=0 : psi=(erfc((y-a/2)/..)-erfc((y+a/2)/..))/2
def psi(y): return (((y-a/2)/(sg*s2)).erfc()-((y+a/2)/(sg*s2)).erfc())/2
yT=a/2+12*sg
J1d=2*quad(lambda y,an: -psi(y)*psi(y).log(analytic=an),0,yT,12)/a
J1d+=arb(0).union(up(2*sg*arb(-60).exp()/a))   # beyond 12 sigma: int -p log p, p<=exp(-z^2/2)/2
loc=-(2*pi*sg*sg).log()-1+(a*a).log()+2*J1d
zb=sum((e*(4*(r/a)/5+4*(r/a)**2/9) for e,r in comps),arb(0)); eps0=sum((e for e,r in comps),arb(0))
mt=X0*b; com=loc/b+mt*zb
# ---- marks: level l>=1 has probability 3/4^l given 'fine', variance sg^2/rr^l
LEV=12
T1=arb(23)
def Wmode(s,pf,rr):  # int w (1-sB)^2 / D
    def D(u): return (1-pf)*(-blur*u).exp()+pf*sum((3*arb(4)**-l*(-blur*u/rr**l).exp() for l in range(1,LEV+1)),acb(0))
    v1=quad(lg(lambda u,an: w(u,an)*(1-s+s*Af(u,an))**2/D(u)),L0,ltm,NP)
    v2=(1-s)**2*quad(lg(lambda u,an: w(u,an)/D(u)),tp.log(),T1,24)
    x=up(sl/abs(D(acb(tp))))*4
    al=arb(4).log()/rr.log(); U=T1.exp()   # 1/D <= e (blur u)^al/(3/4 pf); w<=2 log(2y+1)/(pi u)^2 <= 2 u^{1/4}/(pi u)^2
    assert (2*(pi*U/(2*m0.sqrt()))+1).log()<U**(arb(1)/4)
    tl=(1-s)**2*arb(1).exp()/(arb(3)/4*pf)*blur**al*2/(pi*pi)*U**(al-arb(3)/4)/(arb(3)/4-al)
    return v1+v2+arb(0).union(up(x))+arb(0).union(up(tl))+arb(0).union(up(u0*wmax*3))
# ---- one-variable inequality
def ent(x): return arb(0) if x==0 else x*x.log()
def hneg(u): # u log u+(1-u)log(1-u) upper bound on box, u in [0,1]
    def f(z):
        l,h=lo(z),up(z)
        if h>1: h=arb(1)
        if not l>0: # -> monotone near 0 : x log x in [min,0]
            return arb(0).union(lo(h*h.log()) if h<arb("0.36") and h>0 else arb("-0.368"))
        return z*z.log()
    return f(u)+f(1-u)
def rval(x0,x1,n,lK,Wm,s2v,extra):
    x=arb(x0).union(arb(x1)); u=x-n; m=x*b
    if x1<=1:
        # (1-x)log(1-x)/x + log x : decreasing/increasing safe enclosure
        H=(hneg(x)-(1-x)*lK[0]-x*lK[1])/m
        best=None; xm=(x0+x1)/2
        for f in (1,):
            sp=arb(min(float(ph0/E)*float(b)*xm,float(bb)*.999999))
            best=-2*bb*E+sp*sp*E/m+2*(bb-sp)*ph0
        en=best; q=eps0*m*s2v
    else:
        d=1-u*(1-u)/x; H=(hneg(u)-(1-u)*lK[n]-u*lK[n+1])/m
        en=-E*(2*bb-bb*bb/(d*b)); q=eps0*m*s2v
    return H+com+extra+b*Wm+en+q
def supr(x0,x1,n,lK,Wm,s2v,extra,tgt):
    st=[(x0,x1,0)]; cnt=0; mx=-9.
    while st:
        p,q,dp=st.pop(); v=rval(p,q,n,lK,Wm,s2v,extra); cnt+=1
        if not v<tgt:
            assert dp<26,("dual inequality fails",p,q,float(v)); m=(p+q)/2; st+=[(p,m,dp+1),(m,q,dp+1)]
        else: mx=max(mx,float(up(v)))
    return cnt,mx
lam=Q(P["lam"]); tot=0; rep=[]
JM=16
rrT=Q(P['rrT'])
def RRJ(j): return rr if j<=7 else rrT
def LF(j): return RRJ(j).log()*4/3
def PFJ(j): return pfs[j-1] if j<=2 else (pfs[2] if j<=7 else pfs[3])
import multiprocessing as mp
def _job(j):
    if j==0: v=Wmode(arb(0),pfs[3],rrT)
    else: v=Wmode((X0/(X0*th**j)).sqrt(),PFJ(j),RRJ(j))
    return j,float(up(v))
with mp.get_context('fork').Pool(1) as pool: Wup=dict(pool.map(_job,range(JM+1),chunksize=1))
WU={j:arb(x)*(1+arb(2)**-40) for j,x in Wup.items()}   # upper bounds; the integrals enter with positive sign only
print('modes integrated',round(time.time()-T0,1),flush=True)
lK={0:arb(0),1:q1.log(),2:q2.log()}
xm=1e-3
n,mx=supr(xm,1.0,0,lK,W0h,arb(1),arb(0),lam); tot+=n
assert (arb(xm).log()-q1.log())/b+com+b*W0h+2*bb*(ph0-E)+eps0*b*xm<lam   # x<xm, s'=0, (1-x)log(1-x)<=0, -(1-x)lK0=0
n2,mx2=supr(1.0,float(X0)*(1+1e-14),1,lK,W0h,arb(1),arb(0),lam); tot+=n2; rep.append((0,max(mx,mx2)))
Z=1+q1+q2
Ws={}
for j in range(1,JM+1):
    l_,h_=X0*th**(j-1),X0*th**j; Nl=int(floor(float(lo(l_)))); Nh=int(ceil(float(up(h_)))); cnt=Nh-Nl+1
    wt=om*vr**(j-1); Z+=wt; pf=PFJ(j); s2v=X0/h_; s=s2v.sqrt()
    Wm=WU[j]; Ws[j]=Wm; lk=(wt/cnt).log(); K={i:lk for i in range(Nl,Nh+2)}
    mxj=-9
    if j<=9:
        x=float(lo(l_)); hh=float(up(h_))
        while x<hh:
            nn=int(floor(x)); e=min(hh,nn+1.0); c_,m_=supr(x,e,nn,K,Wm,s2v,pf*LF(j)/b,lam); tot+=c_; mxj=max(mxj,m_); x=e
    else:
        v=-lk/(l_*b)+com+pf*LF(j)/b+b*Wm-E*(2*bb-bb*bb/(b*(1-1/(4*l_))))+eps0*mt; assert v<lam,(j,v); mxj=float(up(v))
    rep.append((j,mxj))
# all j>JM : A_s<=1, same pf, entropy term decreasing (ratio test)
Wf=WU[0]; l_=X0*th**JM
cn=lambda j: X0*th**(j-1)*(th-1)+3
g=lambda j: ((cn(j)).log()-om.log()-(j-1)*vr.log())/(X0*th**(j-1)*b)
v=g(JM+1)+com+pfs[3]*LF(JM+1)/b+b*Wf-E*(2*bb-bb*bb/(b*(1-1/(4*l_))))+eps0*mt
assert v<lam,("tail",v)
assert (th.log()-vr.log())/((cn(JM+1)).log()-om.log()-JM*vr.log())<th-1   # numerator grows slower than theta^j
rep.append(('>%d'%JM,float(up(v))))
Z+=om*vr**JM/(1-vr)
C=E0+Z.log()/(a*a)+lam
for n,v in dict(E0=E0,E=E,phi0=ph0,W0hat=W0h,int_wA2=IA,Wfull=Wf,J1d=J1d,loc=loc,zeta=zb,eps0=eps0,tcross_lo=tm,tcross_hi=tp,Zcost=Z.log()/(a*a),lam=lam,U=C).items(): print(n,v.str(25))
print("modes",[(j,round(x,5)) for j,x in rep]); print("boxes",nb1,nb2,nb3,n5,tot,"trap",trap.str(3))
if target is not None: assert C<target,"target"; print("EXPLORATORY U <",sys.argv[3])
f=110.3295168; print("factor_vs_baseline",((arb("110.3295168"))/C)**3, "vs superseded proposal",(arb("4.44487")/C)**3,"exponent",1/C**3); print("prec",ctx.prec,"sec",round(time.time()-T0,1))
