"""Exploratory profile design. Only the integer outputs enter proofs."""
import numpy as np
from scipy.optimize import minimize
import json
knots=[0,.010,.025,.044,.067,.095,.13,.17,.22,.28,.35,.43,.52,.62,.74,.88,1.04,1.22,1.26,1.48,1.74,2.04,2.40,2.82,3.40]
x=np.unique(np.round(np.r_[np.geomspace(.003,.6,47),np.linspace(.6,1.6,92),np.geomspace(1.6,5,61),np.geomspace(5,60,31)],6))
w=np.log(x[1:]/x[:-1])
def mat(F):
 u=np.minimum(x[None,:]/F[:,None],1)
 return F[:,None]*np.diff((u*np.sqrt(1-u*u)+np.arcsin(u))/np.sqrt(2),axis=1)
F=np.unique(np.r_[np.linspace(.56,2,450),np.geomspace(2,60,301),x])
B=mat(F)
b=1/F;b[-1]=0
ht=2e-6
ff=np.r_[np.linspace(.55,2,6001),np.geomspace(2,60,6201)]
bb=1/ff;bb[-1]=0
C=mat(ff)
def obj(v): return 2*w@v[:-1]**2+2*ht-v[-1]**2,np.r_[4*w*v[:-1],-2*v[-1]]
def design(S,init):
 A=np.c_[B,-np.sqrt(1+S/(2*F**2))]
 r=minimize(obj,init,method='SLSQP',jac=True,bounds=[(0,.71)]*len(w)+[(.5,1.42)],constraints=[dict(type='ineq',fun=lambda v:A@v+b,jac=lambda v:A)],options=dict(maxiter=120,ftol=1e-11))
 p=np.round(r.x[:-1]**2,9)
 h=ht+np.cumsum((p*w)[::-1])[::-1]
 def floor(U):
  a=(C@np.sqrt(p-2*U*p*p)+bb)/np.sqrt(1+S/(2*ff**2))
  return int((a.min()-.000025)*1e6)
 t0,t1=floor(0),floor(.125)
 print(S,r.success, round(-2/3*r.fun,6),t0,t1,round(2/(t0/1e6)**2-S,4),round(p.max(),4),flush=True)
 return [round(1000*S),t0,t1,np.rint(p*1e9).astype('int64').tolist()],r.x,h
if __name__=='__main__':
 v=np.r_[.4*np.minimum(x[:-1],x[:-1]**-2),1.2]
 rows=[];prev=None
 for s in knots:
  row,v,h=design(s,v)
  if prev is not None:
   rate=s*(prev-h)/(s-last)/h
   print('rate',rate.max(), 'shear',np.max((np.array(row[-1])*1e-9)**2/h))
  prev=h;last=s
  rows.append(row)
 json.dump(dict(x=np.rint(x*1e6).astype('int64').tolist(),rows=rows),open('full.json','w'))
