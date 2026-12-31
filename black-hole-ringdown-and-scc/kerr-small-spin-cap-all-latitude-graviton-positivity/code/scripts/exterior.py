# Matched exterior integrals with finite heat factors, explicit remainders and
# the additional small-u charge on the far chart.
if not __debug__:
    raise SystemExit("Verification requires assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import sys
from flint import arb,ctx
ctx.prec=int(sys.argv[1]); print('bits',ctx.prec)
a0=arb('1e-8')
pi=arb.pi(); f=lambda x:float(x.upper()); lo=lambda x:float(x.lower()); V=1/(4*pi*pi); hh=1/(2*pi); L2=2*arb(2).log(); e1=arb(1).exp()
S=lambda v:arb(repr(float(v)))
def h(v): return v/((2*pi*v).exp()-1)
def mod(z,H=arb(0)):
    assert H<1; w=z/(1-H).sqrt(); return 1+L2*((w*w/4).exp()*(1+pi.sqrt()*w)/(1-H)-1)
SL=1+arb('2e-3')
r20=arb('0.65894'); r9=arb('0.30303')
def Lam(M,r): return (arb('0.44')*M+hh)*(-r*M).exp()*(1+arb('1e-6'))
Mc=55; Ec=arb(55)*arb(55).sqrt()
def dens(E,u,s,rp,nu=arb(0),eta=None,H=arb(0)):    # Lemma H, both helicities
    z=8*arb(2).sqrt()*s*s.sqrt()*rp+arb('1e-5')
    if eta is not None: z=z+2*(2*s).sqrt()*nu*u
    v=(s*E).exp()*2*(8*s*u).cosh()*mod(z*(1+arb('1e-8')),H)/s*SL
    if eta is not None:
        assert 0<nu<20 and arb('0.0001')<s<1
        v=v*(nu*nu*(1+arb('1e-8'))/(4*eta*s)+arb('.0005')).exp()/(1-eta).sqrt()
    return v
def best_dens(E,u,rp):                             # optimise s over a grid (each value is a valid bound)
    return min((dens(E,u,S(s),rp) for s in ((.0025,.005,.01,.02,.03,.045,.07,.1,.14,.2,.3,.45) if f(E)>6 else (.1,.14,.2,.3,.45,.7,1.,1.5,2.2,3.2,4.5,7.,10.))),key=f)
def shells(M0,umax,xi,r=r20):
    T=arb(0);M=arb(M0);c=arb('1.05')
    for j in range(260):
        M1=M*c;E1=M1*M1.sqrt();U=umax(E1);s=1/E1
        T+=Lam(M,r)*V*U**3/3*dens(E1,U,s,(U/xi).sqrt());M=M1
    assert M>10**6
    return T+arb('1e-30')
# ---- exterior charges (heat comparison) ------------------------------------------------------
xi=arb('3.6'); s=1/Ec
P1=arb('0.02'); D1=hh*V*P1**3/3*dens(Ec,P1*xi,s,P1.sqrt())
P2=arb(24); D2=h(arb(4))*V*P2**3/3*dens(Ec,P2*xi,s,P2.sqrt())
D3=arb(0)
for k in range(24,120):
    p0,p1=arb(k),arb(k+1); s3=1/p1**3
    D3+=h(arb('0.011')*p0*p0)*V*p1*p1*dens(p1**3,p1*xi,s3,p1.sqrt())
D3+=arb('1e-30')
edge=arb('0.239')**2*24**3-arb('8.05')/(arb('0.239')*24); assert edge>Ec
pm=lambda E: xi*((E+2)/arb('0.0571')).root(3) if (E+2)/arb('0.0571')>arb(24)**3 else xi*arb(24)
D4=shells(Mc,pm,xi); direct=D1+D2+D3+D4
# The last translated ledger row includes g = .53, even inside the direct overlap.
x0=arb('3.55998')
assert x0*arb('.53')**2 < 1
B1=arb('0.005'); T1=hh*V*B1**3/3*dens(Ec,B1,s,(B1/x0).sqrt())
B2=arb(12); T2=h(arb(4))*V*B2**3/3*dens(Ec,B2,s,(B2/x0).sqrt())
best=None
for sn in ('0.01','0.012','0.014'):
    for ln in ('0.8','1','1.2'):
        for en in ('0.8','0.85'):
            ss,la,et=arb(sn),arb(ln),arb(en); T=arb(0)
            for k in range(24):
                b1=arb(k+1)/2;b0=arb(k)/2;rp=(b1/x0).sqrt();H=2*ss*la*rp*SL
                T+=hh*V*(b1**3-b0**3)/3*(-60*la).exp()*(dens(Ec,b1,ss,rp,la,et)+dens(Ec,b1,ss,rp,la,et,H))
            if best is None or f(T)<f(best): best=T
T3=best; T4=shells(Mc,lambda E:arb(12),x0)
def cell(b0,b1,x0):
    best=None; w=V*(b1**3-b0**3)/3; rp=(b1/x0).sqrt(); D=(b0*b0/2)/(b1/x0).sqrt()
    for Mst in (20,22,24,26,28,30,34,38,44,52,60,80,110,150,200,300):
        Es=arb(Mst)*arb(Mst).sqrt(); A=h(b0*b0/2)*w*dens(Es,b1,1/Es,rp); C=arb(0);M=arb(Mst)
        for j in range(120):
            M1=M*arb('1.04');E1=M1*M1.sqrt();C+=Lam(M,r20)*w*dens(E1,b1,1/E1,rp);M=M1
        assert M>2000
        C+=arb('1e-30'); Bb=None
        for sg in (0.1,0.2,0.3,0.4,0.6,0.9):
            for en in (0.8,0.88):
                ss=S(sg)/b1; et=S(en); la=S(float((D/(2*(1/(4*et*ss)+2*ss*b1*b1))).mid()))
                v=hh*w*(-la*D).exp()*dens(Es,b1,ss,rp,la,et)
                if Bb is None or f(v)<f(Bb): Bb=v
        t=A+Bb+C
        if best is None or f(t)<f(best): best=t
        if f(C)<f(Bb): break
    return best
T5=arb(0); b=arb(12)
for k in range(64): T5+=cell(b,b+arb(1)/4,x0); b=b+arb(1)/4
T5=T5+arb('1e-6'); trans=T1+T2+T3+T4+T5
# ---- low frequency: omega<=wl=min(1e7,1/(100 a0)) crude count, wl<=omega<=1e10 (b<=1e5 a0) full h below E=28 and the kappa<=1 contour rate above --------
WL=min(arb(10)**7,1/(100*a0),key=f); assert f(WL)>=1e4
low=a0**3*V*hh*10*(64*WL**3/3+1000*WL)
assert a0*WL<arb('0.02')
bl=arb(10)**5*a0*arb('1.01'); bl=bl if bl>arb('1e-4') else arb('1e-4')
low2=V*bl**3/3*hh*dens(arb(28),bl,arb(1)/28,arb('1e-2'))+shells(arb('9.2'),lambda E:bl,arb(1),arb('0.0669'))
U=arb('0.1'); E20=20*arb(20).sqrt()
strip=hh*V*U**3/3*dens(E20,U,1/E20,(U/100).sqrt())+shells(20,lambda E:U,arb(100))
for name in 'D1 D2 D3 D4 T1 T2 T3 T4 T5 strip direct trans low low2'.split():
    print(name,globals()[name].str(18))
for name,value,bound in [('common',low+low2+arb('1e-7'),'0.000003'),
                         ('direct',direct+arb('0.000003'),'0.000070'),
                         ('mid',trans+arb('0.000003'),'0.00125'),
                         ('far',trans+strip+arb('0.000003'),'0.002')]:
    print(name,value.str(18),'<',bound)
    assert value<arb(bound)
print('PASS')
