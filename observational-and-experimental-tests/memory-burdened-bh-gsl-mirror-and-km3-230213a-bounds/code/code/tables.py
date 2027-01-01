if not __debug__: raise SystemExit("run without -O")
from shower import *
# azimuth average around Galactic centre and analytic rotation average cos zenith weighting
def acceptance(c,latitude,cut):
 phi=np.arange(1024)*2*pi/1024;B=np.radians(-28.936);L=np.radians(latitude)
 sd=c[:,None]*np.sin(B)+np.sqrt(1-c[:,None]**2)*np.cos(B)*np.cos(phi)
 a=sd*np.sin(L);b=np.sqrt(1-sd**2)*np.cos(L)
 h=np.arccos(np.clip((np.cos(np.radians(cut))-a)/b,-1,1))
 return np.mean(a*h+b*np.sin(h),axis=1)
def pattern(latitude,cut,n):
 c,v=nodes(-1,1,n);p=acceptance(c,latitude,cut)*v
 return np.einsum('i,ij->j',p/p.sum(),np.array([column(t) for t in c]))
pars={'KG':(49.1,40),'KAS':(49.1,20),'AugLow':(-35.2,52),'AugMid':(-35.2,60),'AugHi':(-35.2,60),'TA':(39.3,55)}
cols={}
for key,par in pars.items():
 for n in [160,480]:
    col=pattern(*par,n);e=np.array([1.38e7,2e8,1e9,3e9])
    print(key,n,attenuation(e,col)/attenuation(e),col.sum()/D)
 cols[key]=col
for cp in [0,np.cos(np.radians(216.06))*np.cos(np.radians(-11.13))]:
 c,v=nodes(-1,cp,360); print('cos psi',cp,'sky fraction',np.dot(v,[column(t).sum() for t in c])/(2*D),'length kpc',column(cp).sum()/.4/pc/1000)
print('anticentre',column(-1).sum()/.4/pc/1000)
# Input spectra for direct integration in Arb. Emission N,G. Nu transfer per flavour.
# Photon columns use energy-dependent geometric averaging. The last is full sky.
keys=list(pars)
with open('data/limits.txt','w') as f:
 for j,k in enumerate(keys):
    for e,v in zip(*limits[k][:2]):print(j,k,e,v,file=f)
for m in [0,22000,30000,70000,100000,200000,500000,1000000]:
 if not m:E,N,G=np.loadtxt('data/burst120.txt').T
 else:
    E=np.geomspace(1e4,2e11,950);N,G=emission(m,E)
 nu=(N+(cosmo(E,N)/D if m else 0))/3
 gs=[G*attenuation(E,col)/D for col in [*cols.values(),dark]]
 np.savetxt('data/input'+str(m)+'.txt',np.array([E,N,G,nu,*gs]).T,fmt='%.13g')
print('primary peak test')
E=np.geomspace(1e5,5e9,2500);M=1.025e5
n,g=emission(M,E,mode='primary')
z,dz=nodes(0,20,280);eg=2.99792458e10*1.264416e-6*Mpc/67.4e5*np.sum(np.interp(E[:,None]*(1+z),E,n,right=0)*dz/np.sqrt(.315*(1+z)**3+.685),axis=1)
D200=2.148e22
for spec in [(D200*n+eg)/3,D200*g]:
 a=spec*E**2; j=a.argmax()
 print(E[j]/(1.0572609e13/M),a[j]/(4*pi*M*5.6095886e23)*3*.397293*(M/1e9)**3/1e28,eg[j]/(n[j]*D200+eg[j]))
