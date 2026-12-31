import os
for k in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='1'
import numpy as np
from scipy.optimize import minimize
def mesh(n=65,low=.008):
 return np.unique(np.round(np.r_[0,np.geomspace(low,.6,42),np.linspace(.6,1.65,n),np.geomspace(1.65,5,52),np.geomspace(5,30,14)],6))
def mat(F,x):
 u=np.minimum(x[None,:]/F[:,None],1)
 return F[:,None]*np.diff((u*np.sqrt(1-u*u)+np.arcsin(u))/np.sqrt(2),axis=1)
def run(j,n=92,ht=.000005):
 x=mesh(n)[1:]
 w=np.log(x[1:]/x[:-1])
 F=np.unique(np.r_[np.linspace(.73,1.95,501),np.geomspace(1.95,30,230),x[5:]])
 B=mat(F,x)
 b=1/F;b[-1]=0
 L=np.triu(np.broadcast_to(w,(len(w),len(w))),1)
 def val(v):
  p=v[:-1]**2;h=ht+np.einsum("ij,j->i",L,p)
  D=1+8*j*j*h
  a=1-2*j*j*p/D
  K=v[:-1]*np.sqrt(a)
  d=(2*a-1)/np.sqrt(a)
  e=8*j**4*v[:-1]*p/D**2/np.sqrt(a)
  jac=np.diag(d)+e[:,None]*L*2*v[None,:-1]
  return np.einsum("ij,j->i",B,K)+b-v[-1],np.c_[np.dot(B,jac),-np.ones(len(B))]
 def obj(v): return 2*np.dot(w,v[:-1]**2)+2*ht-v[-1]**2,np.r_[4*w*v[:-1],-2*v[-1]]
 init=np.r_[.4*np.minimum(x[:-1],x[:-1]**-2),1.2]
 def shear(v):
  h=ht+np.einsum("ij,j->i",L,v[:-1]**2)
  return 16*h**2+2*h/j**2-v[:-1]**4*1.001, np.c_[(32*h+2/j**2)[:,None]*L*2*v[None,:-1]-np.diag(4.004*v[:-1]**3),np.zeros(len(w))]
 r=minimize(obj,init,method='SLSQP',jac=True,bounds=[(0,.82)]*len(w)+[(1,1.4)],constraints=[dict(type='ineq',fun=lambda v:val(v)[0],jac=lambda v:val(v)[1]),dict(type='ineq',fun=lambda v:shear(v)[0],jac=lambda v:shear(v)[1])],options=dict(maxiter=120,ftol=1e-10))
 p=np.round(r.x[:-1]**2,9)
 h=ht+np.einsum("ij,j->i",L,p)
 ff=np.r_[np.linspace(.68,2,3501),np.geomspace(2,30,1001)]
 k=np.sqrt(p-2*j*j*p*p/(1+8*j*j*h))
 m=np.einsum("ij,j->i",mat(ff,x),k)+1/ff;m[-1]-=1/30
 c=2/3*(m.min()**2-2*(ht+np.dot(w,p)))
 print(j,r.success,-2/3*r.fun,r.x[-1],c,ff[m.argmin()],np.min(16*h**2+2*h/j**2-p*p),flush=True)
 return x,p,c

def emit(name,x,p,J,c):
 with open('weights/'+name+'.txt','w') as f:
  print(round(J*1e9),round(c*1e9),5000,len(p)+1,file=f)
  print(0,*np.rint(x*1e9).astype('int64'),file=f)
  print(0,*np.rint(p*1e9).astype('int64'),file=f)
 print(name,p.max(),np.diff(x)@p**1.5, 'heuristic cost (1.06, not certified)', np.diff(x)@p**1.5*1.39*2*np.sqrt(2)*2/7*1.06,flush=True)
if __name__=='__main__':
 x,p,c=run(.003)
 emit("new",x,p,.5,.6401)
 x,p,c=run(.5,54)
 emit("full",x,p,.5,.5801)

 x,p,c=run(.27,55)
 emit("timed",x,p,.316,.622)
