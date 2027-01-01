"""Alternative 22000 g calculation from tabulated primary-plus-shower yields."""
if not __debug__: raise SystemExit("run without -O")
import numpy as np
EK,AK=np.loadtxt('data/KM.txt').T
EI,LI=np.loadtxt('data/IC9lim.txt').T
EA,LA=np.loadtxt('data/AUGlim.txt').T
TK=335*86400.
hbar=6.582119569e-25; hbarc=1.973269804e-14; GeVg=5.60958860e23; pc=3.0856775814913673e18; yr=3.15576e7
MP=2.176434e-5; tP=5.391247e-44; c=2.99792458e10
TH=lambda M:1.0572609e13/M
# ---------- halo: NFW rho0=0.4 GeV/cm3 at 8.2 kpc, rs=20 kpc
kpc=1e3*pc; R0=8.2; rs=20.; rho0=0.4*(R0/rs)*(1+R0/rs)**2
sg=np.concatenate([np.linspace(0,30,1201),np.geomspace(30.3,250,120)])
def column(cospsi,lam=np.inf):
    r=np.sqrt(np.maximum(sg**2+R0**2-2*sg*R0*cospsi,1e-6)); rho=rho0/((r/rs)*(1+r/rs)**2)
    return np.trapezoid(rho*np.exp(-sg/lam),sg)*kpc
cx,cw=np.polynomial.legendre.leggauss(64)
def Dbar(lam=np.inf): return 0.5*sum(w*column(x,lam) for x,w in zip(cx,cw))
D0=Dbar()
# ---------- photon mean free path on the CMB (isotropic blackbody) [kpc]
me=0.51099895e-3; Tc=2.7255*8.617333e-14
def lam_cmb(E):
    s=4*me**2*np.logspace(1e-6,7,4000); b=np.sqrt(1-4*me**2/s); r0=2.8179403e-13
    sig=0.5*np.pi*r0**2*(1-b*b)*((3-b**4)*np.log((1+b)/(1-b))-2*b*(2-b*b))
    inner=Tc/np.pi**2/hbarc**3*(-np.log(-np.expm1(-np.minimum(s/(4*E*Tc),700))))
    rate=np.trapezoid(s*sig*inner,s)/(8*E*E)
    return 1/rate/kpc if rate>0 else np.inf
N90=2.44
XK=lambda E:4*np.pi*TK*np.interp(E,EK,AK)
inv=lambda E,a,b:np.where((E>=a[0])&(E<=a[-1]),N90/np.log(10)*E/np.interp(E,a,b),0.)
XI9=lambda E:np.where(E>=2e7,inv(E,EI,LI),0.); XA=lambda E:inv(E,EA,LA)
def I(y,E): return np.trapezoid(y*E,np.log(E))
CAL=(5.8/0.075-1)/(31.21+27.36)*1.005     # calibrate IC9+Auger to the published joint-fit ratio
IC126=70/31.21                             # calibrate IC to the published ~70 events at 5.8e-8
KM2=1e10*yr                                # (cm2 s) per (km2 yr)
# integral photon limits: (E_th GeV, km^-2 sr^-1 yr^-1, label)
LIM=[(5e7,13.8,'Auger433'),(8e7,13.5,'Auger433'),(1.2e8,13.3,'Auger433'),(2e8,2.72,'AugerHeCo'),(3e8,2.50,'AugerHeCo'),(5e8,2.74,'AugerHeCo'),
     (1e9,.0403,'AugerHyb'),(2e9,.01113,'AugerHyb'),(3e9,.0035,'AugerHyb'),(5e9,.0023,'AugerHyb'),(1e10,.0021,'AugerHyb')]
DEC={'Auger433':1.50,'AugerHeCo':1.52,'AugerHyb':1.51,'KASCADE':0.70,'KG':0.70}   # field-of-view D-factor / sky mean
LIM+=[(e,v*KM2,'KASCADE') for e,v in ((6.05e5,2.67e-14),(1.502e6,1.46e-15),(3.673e6,1.73e-16),(8.603e6,8.77e-17),(1.861e7,4.47e-17))]+[(1.38e7,1.19e-17*KM2,'KG'),(1.98e8,8.32e-17*KM2,'KG')]
rhoc=1.2606e-6*1.0; H0=67.36*1e5/(1e6*pc); Om,OL=.3153,.6847
def one(M):
    T=TH(M)
    E,nu,ga=np.loadtxt('data/comparison.txt').T
    Mg=M*GeVg
    gal=D0/(4*np.pi*Mg)*nu/3
    zz=np.linspace(0,20,300); eg=np.zeros_like(E)
    for i,e in enumerate(E):
        eg[i]=c*rhoc/(4*np.pi*Mg)*np.trapezoid(np.interp(e*(1+zz),E,nu/3,right=0)/(H0*np.sqrt(Om*(1+zz)**3+OL)),zz)
    ph=gal+eg
    lg=np.geomspace(1e4,40*T,40); Da=np.interp(np.log(E),np.log(lg),[Dbar(lam_cmb(x)) for x in lg])
    gam=Da/(4*np.pi*Mg)*ga
    sel=(E>=7.2e7)&(E<=2.6e9); en=np.geomspace(7.2e7,2.6e9,3000); P=np.interp(en,E,ph)
    nK,nI,nA=[I(P*X(en),en) for X in (XK,XI9,XA)]
    J=[(I(np.where(E>=e,gam,0),E)*KM2/v*DEC[l],l,e) for e,v,l in LIM]

    tot=nK+IC126*nI+CAL*nA
    print("uncorrected counts",nK,nI,nA)
    print("combined count",tot,"strongest photon comparison",max(J))
    print("maximum ratio",max(J)[0]/tot)
    assert abs(max(J)[0]/tot-2.71426596815)<1e-8
one(22000)
