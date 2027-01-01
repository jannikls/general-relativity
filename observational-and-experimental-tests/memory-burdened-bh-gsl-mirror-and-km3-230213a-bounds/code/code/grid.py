if not __debug__: raise SystemExit("run without -O")
"""Additional independent f=1 numerical tests on actual archive mass nodes.
Bands are fixed truth energies. Results are diagnostics, without a detector likelihood."""
from tables import *
x=np.loadtxt('data/thoss.txt')
u=np.unique(np.r_[np.geomspace(1e4,3e12,1050),np.concatenate([a[0] for a in limits.values()]),E0,E1,2e7,
                      *[tab(k)[0] for k in ['KM','IC12','AUG']]])
u=u[(u>=1e4)&(u<=3e12)]
def measure(M):
 n,g=emission(M,u);q=(D*n+cosmo(u,n))/3
 fac=1/(4*pi*M*5.60958860e23)
 sk=fac*q
 K,I,A=[integral(u,sk*X(s,u),E0,E1) for s in ['KM','IC12','AUG']]
 wide=sum(integral(u,sk*X(s,u),2e7,5e10) for s in ['KM','IC12','AUG'])
 R=[]
 for key,col in cols.items():
    ga=fac*g*attenuation(u,col)*unit
    R.extend(integral(u,ga,e)/l for e,l in zip(*limits[key][:2]))
 return [K,I,A,wide,*R]
a=[]
for M0 in x[:,0]:
 if M0<1e3 or M0>=1e10:continue
 a.append([M0,*measure(M0/2)])
np.savetxt('data/dmfold.txt',a,fmt='%.17g')
from scipy.optimize import linprog
masses=sorted(set([4000,6000,10000,50000,70000,85000,100000,120000,150000,200000,250000,300000,400000,500000,700000,1000000,1500000,2000000]+list(range(15000,40001,1000))))
arr=np.array([measure(m) for m in masses])
R=arr[:,4:]/arr[:,:3].sum(axis=1)[:,None]
np.savetxt('data/mix.txt',np.c_[masses,arr[:,:4]/arr[:,:3].sum(axis=1)[:,None],R],fmt='%.16g')
for label,r in [('all',R),('noKG',R[:,5:]),('wide',arr[:,4:]/arr[:,3,None])]:
 n,b=r.shape;ans=linprog(np.r_[np.zeros(n),1],np.c_[r.T,-np.ones(b)],np.zeros(b),np.array([np.r_[np.ones(n),0]]),[1])
 print(label,'minimum single',r.max(axis=1).min(),'at',masses[r.max(axis=1).argmin()],'minimum mixture',ans.fun)
 print('masses',[(m,float(v)) for m,v in zip(masses,ans.x[:-1]) if v>1e-8])
 print('dual',[(j,float(-t)) for j,t in enumerate(ans.ineqlin.marginals) if -t>1e-8])
