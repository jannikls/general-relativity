"""Numerical benchmark only. Use the reduced HDMSpectra grids, combine over SM helicities
first, then integrate over log parent energy. x*dN/dx and delta are separate."""
if not __debug__: raise SystemExit("run without -O")
from exposure import *
import json
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
from scipy.optimize import brentq
from pathlib import Path
w,*y=np.loadtxt('data/greybody.txt').T
fns=[CubicSpline(np.log(w*4*pi),np.log(a)) for a in y[:3]]
def src(i,x):
 return np.where((x>w[0]*4*pi)&(x<w[-1]*4*pi),np.exp(fns[i](np.log(np.clip(x,w[0]*4*pi,w[-1]*4*pi)))),0.)
def load():
    for group in json.loads(Path("data/kernels.json").read_text()):
        yield [(t,i,*map(np.asarray,x)) for t,i,*x in group]
out,delta=load()
def frags(scale,xx,endpoint=1.,test=False):
 # aggregate continuous and line parts on a shared grid, then interpolate in log Q
 nq=3 if test else 2
 D=np.zeros((nq,3,len(xx))); lines=D[:,:,0].copy()
 for t,i,q,v in delta:
    if t<nq: lines[t,i]+=np.interp(np.log10(scale),q,v)
 for t,i,x,q,F in out:
    if t>=nq:continue
    a=np.log10(scale);j=np.clip(q.searchsorted(a)-1,0,len(q)-2)
    u=np.clip((a-q[j])/(q[j+1]-q[j]),0,1)
    g=F[j]*(1-u)+F[j+1]*u
    D[t,i]+=np.interp(xx,x,g,left=0,right=0)
    if endpoint<1:
        grid=np.r_[endpoint,x[x>endpoint]]
        lines[t,i]+=np.trapezoid(np.interp(grid,x,g),grid)
 return D,lines
hbar=6.582119569e-25; pc=3.0856775814913673e18; year=31557600; Mpc=pc*1e6
def emission(M,E,N=440,mode='full'):
 T=1.0572609e13/M
 # x integration on union of interpolation knots plus log mesh
 ep=.9 if mode=='lump' else 1.
 x=np.unique(np.r_[np.geomspace(1e-6,ep,N),np.concatenate([a[2] for a in out])])
 x=x[(x<=ep)&(x>=1e-6)]
 dx=np.gradient(np.log(x));dx[[0,-1]]*=.5
 if mode=='primary':return np.array([6*src(1,E/T),2*src(2,E/T)])/hbar
 D,L=frags((2 if mode=='lowQ' else 5)*T,x,ep)
 Y=np.zeros((2,len(E)))
 for i in range(3):
    kernel=src(i,E[:,None]/T/x)
    Y+=np.einsum('ij,tj->ti',kernel,D[:,i]*(dx/x)) + L[:,i,None]*src(i,E/T)
 return Y/hbar
# exact NFW angular mean at fixed path distance analytically, split about observer radius
def nodes(a,b,n):
 u,v=roots_legendre(n);return a+(u+1)*(b-a)*.5,v*(b-a)*.5
R=8.2;rs=20;rho=.4*R/rs*(1+R/rs)**2
r,wt=[np.r_[a,b] for a,b in zip(nodes(0,R,180),nodes(R,250,300))]
dark=rho*rs**2/(2*r*R)*(1/(1+abs(R-r)/rs)-1/(1+(R+r)/rs))*wt*1000*pc
D=dark.sum()
def column(cp):
 rad=np.sqrt(R**2+r*r-2*r*R*cp)
 return rho*rs/rad/(1+rad/rs)**2 * wt*1000*pc
def meanpath(E):
 # Breit-Wheeler on blackbody
 me=.51099895e-3; temp=2.7255*8.617333e-14
 t=np.geomspace(1+1e-9,1e9,7000);b=np.sqrt(1-1/t)
 sigma=pi*(2.8179403e-13)**2/2/t*((3-b**4)*np.log((1+b)/(1-b))-2*b*(2-b*b))
 y=t*me**2/(E*temp)
 integral=np.trapezoid(t*sigma*(-np.log(-np.expm1(-y))),t)
 return 1/(max(1e-150,integral)*2*me**4*temp/(pi**2*(1.973269804e-14)**3*E**2)*pc*1e3)
gg=np.geomspace(1e4,1e12,220)
tau=np.exp(-r[None,:]/np.array([meanpath(e) for e in gg])[:,None])
def attenuation(e,dark=dark):return np.interp(np.log(e),np.log(gg),np.sum(tau*dark,axis=1))
def cosmo(E,Y):
 z,dz=nodes(0,20,180);Z=1+z
 y=np.interp(E[:,None]*Z,E,Y,right=0)
 return 2.99792458e10*1.2606e-6*Mpc/67.36e5*np.sum(y*dz/np.sqrt(.3153*Z**3+.6847),axis=1)
# E in GeV. Photon ceilings km^-2 sr^-1 yr^-1
unit=1e10*year
limits={
 'KG':([1.38e7,3.29e7,8.30e7,1.98e8,2.92e8],np.array([1.19,8.51,8.64,8.32,3.89])*1e-17*unit,.7),
 'KAS':([2.48e5,6.05e5,1.502e6,3.673e6,8.603e6,1.861e7],np.array([4.02e-13,2.67e-14,1.46e-15,1.73e-16,8.77e-17,4.47e-17])*unit,.7),
 'AugLow':([5e7,8e7,1.2e8,2e8],[13.8,13.5,13.3,13.6],1.50),
 'AugMid':([2e8,3e8,5e8,1e9],[2.72,2.50,2.74,3.55],1.52),
 'AugHi':([1e9,2e9,3e9,5e9,1e10],[.0403,.01113,.0035,.0023,.0021],1.51),
 'TA':(10**np.arange(9.5,11.1,.5),[.0032,.0023,.00082,.00030],.70)}
def integral(E,Y,a,b=None):
 if b is None:b=E[-1]
 if a>=b:return 0.
 x=np.r_[a,E[(E>a)&(E<b)],b]
 return np.trapezoid(np.interp(x,E,Y,right=0,left=0)*x,np.log(x))
en=np.geomspace(E0,E1,3501);Xn=model(en)
def fold(E,N,G,galonly=False):
 scale=1 if galonly else D
 nu=(N+(0 if galonly else cosmo(E,N)/D))*scale/3
 ga=G*attenuation(E)*scale/D
 K,I,A,B,C=np.trapezoid(Xn*np.interp(en,E,nu,right=0)*en,np.log(en),axis=1)
 tot=K+I+A;old=K+B+C
 if tot==0:return {}
 a={}
 for name,(energies,uls,fac) in limits.items():
    a[name]=max(integral(E,ga,e)*unit*fac/v for e,v in zip(energies,uls))
 e=np.geomspace(1e4,1e6,12)
 col=np.mean([column(np.cos(l*pi/180)*np.cos(.03)) for l in np.linspace(125,235,9)],axis=0)
 a['LH']=max(attenuation(e,col)*scale/D*np.interp(e,E,G,right=0)/(4.4e-18*(e/5e4)**-2.99*1.29))
 no=max(v for k,v in a.items() if k!='KG')
 peak=max(a.values())
 return dict(K=K,I=I,A=A,total=tot,old=old,share=K/tot,**{k:v/tot for k,v in a.items()},R=peak/tot,Rold=peak/old,without=no/tot,cap=K/peak,Rold_no=no/old,
             nuPeak=max(E**2*nu)/tot,atPeV=np.interp(1e6,E,nu)*1e12/tot,
             ratio220=np.interp(2.2e8,E,G)/np.interp(2.2e8,E,N) if np.interp(2.2e8,E,N)>0 else 0,
             ratioBand=integral(E,G,E0,E1)/integral(E,N,E0,E1),
             gamma13=integral(E,ga,1.38e7)*unit*.7, gamma50=integral(E,ga,5e7)*unit*1.5)
def run():
 import csv
 print('D, L',D,D/.4/pc/1000,'lengths kpc',[(e,meanpath(e)) for e in [1e6,3e6,1e7,5e7,2e8,1e9]])
 xx=np.geomspace(1e-6,1,5000);Dff,L=frags(5e8,xx,1,True)
 print('energy sum per spin', (np.trapezoid(Dff,xx,axis=2)+L).sum(axis=0)/[4,90,24])
 E=np.geomspace(1e4,2e11,950)
 def row(M,mode='full',n=440):
    n,g=emission(M,E,n,mode)
    a=fold(E,n,g)
    if not a:return
    norm=4*pi*M*5.6095886e23
    a.update(fitk2=(4*pi*(M/2.176434e-5)**2)**2*norm/a['total'],tauFit=3*.397293*(M/1e9)**3*a['total']/norm)
    return dict(M=M,mode=mode,**a)
 with open('results/scan.csv','w') as f:
    rows=sorted(set([4000,6000,10000,50000,70000,85000,100000,120000,150000,200000,250000,300000,400000,500000,700000,1000000,1500000,2000000]+list(range(15000,40001,1000))))
    for j,M in enumerate(rows):
        a=row(M)
        if j==0:wrt=csv.DictWriter(f,fieldnames=a);wrt.writeheader()
        wrt.writerow(a)
    for mode in ['primary','lump','lowQ','fine']:
        for M in [22000,30000,70000,100000,200000]:
            wrt.writerow(row(M,mode,940 if mode=='fine' else 440))
 print('fractions detected above 72,110 PeV Galactic, no reconstructed-energy convolution')
 for M in [2e5,1e6,2e6,4e6,5e6,6.3e6]:
    n,g=emission(M,E);y=n*X('KM',E)
    print(M,*[integral(E,y,t,E1)/integral(E,y,1e5,E1) for t in (E0,1.1e8)])
 for count in (60,120):
    lm,w=nodes(np.log(3e3),np.log(3e9),count)
    F=np.zeros((2,len(E))); W=[]
    for M,wt in zip(np.exp(lm),w):
        y=emission(M,E,300)*3*.397293*(M/1e9)**3*wt
        W.append(integral(E,y[0]*val('KM',E),E0,E1)); F+=y
    a=fold(E,*F,True)
    print('burst',count,a)
    np.savetxt('data/burst'+str(count)+'.txt',np.c_[E,F.T],fmt='%.13g')
    valcum=(np.cumsum(W)-.5*np.array(W))/sum(W);med=np.exp(np.interp(.5,valcum,lm))
    dist=np.sqrt(sum(W)/3/(4*pi))/pc
    print('burst d,near,L,median,k335,Nnu60,ratio',dist,dist/(3*D/.4/pc),D/.4/pc,med,brentq(lambda k:3*.397293*(med/1e9)**3*(4*pi*(med/2.176434e-5)**2)**k/(2*k+3)-335*86400,0,2),integral(E,F[0],6e7),a['atPeV']/(1.44e-6*10**-2.37))
    print('d1PeV-1EeV',np.sqrt(integral(E,F[0]*val('KM',E),1e6,1e9)/3/(4*pi))/pc)
    for k in [0,.6,1]:
        m=lambda h:((h*3600)*(2*k+3)*1e27/(3*.397293*(4*pi/(2.176434e-5)**2)**k))**(1/(2*k+3))
        M=np.sqrt(m(8.85)*m(13.47));e=np.geomspace(1e3,50*1.0572609e13/M,650)
        g=emission(M,e)[1]*(13.47-8.85)*3600/(4*pi*(dist*pc)**2*(4*pi*(M/2.176434e-5)**2)**k)
        print('rough LHAASO precursor',k,M,integral(e,g,1e3)*3.9e8,integral(e,g,1e5)*5e9)
if __name__=='__main__':run()
