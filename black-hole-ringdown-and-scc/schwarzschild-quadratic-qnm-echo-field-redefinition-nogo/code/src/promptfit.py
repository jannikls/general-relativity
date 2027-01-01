"""Sensitivity of a prompt exponential fit to a change in basis."""
import sys
sys.path.insert(0,'scratch')
from td import *
u,p,q=strain44(np.load('scratch/ref.npy'))
w=.3736716844180418-.0889623156889357j
v=.3467109968791634-.2739148752912348j
a=.8091783775322391-.0941639609889232j
b=.796631532-.284334349j
for start in (8,12,16,20,24,28):
 keep=(u>=start)&(u<=start+40)
 def fit(x,W):
  A=np.exp(-1j*np.outer(u[keep]-start,W))
  c=np.linalg.lstsq(A,x[keep],rcond=None)[0]
  return c[0]
 R=fit(q,[2*w,a,b,w+v,2*v,0,-2*w.conjugate(),-a.conjugate()])/fit(p,[w,v,-w.conjugate(),-v.conjugate(),0])**2
 print(start,R,'relative residual to target',abs(R-(.153122626964-.010443911003j))/.1534783834)
# Include the slowly varying tail and the mirror 441.
for start in (8,12,16,20,24,28):
 keep=(u>=start)&(u<=start+40)
 def fit2(x,W,k):
  A=np.exp(-1j*np.outer(u[keep]-start,W))
  A=np.column_stack([A]+[(start/u[keep])**i for i in range(k,k+3)])
  c=np.linalg.lstsq(A,x[keep],rcond=None)[0]
  return c[0]
 R=fit2(q,[2*w,a,b,w+v,2*v,0,-2*w.conjugate(),-a.conjugate(),-b.conjugate(),-w.conjugate()+w],5)/fit2(p,[w,v,-w.conjugate(),-v.conjugate(),0],3)**2
 print('tail',start,R,'relative residual to target',abs(R-(.153122626964-.010443911003j))/.1534783834)
