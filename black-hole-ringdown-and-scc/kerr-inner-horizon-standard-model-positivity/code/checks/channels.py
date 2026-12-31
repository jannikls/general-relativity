if not __debug__:raise SystemExit('assertions needed')
# Evaluate two independent Jacobi systems normalized in Lebesgue dx, x=cos(theta).
import numpy as np
from scipy.special import eval_jacobi,roots_jacobi
import sys
def squares(s,m,c,x):
 a,b=abs(m+s),abs(m-s)
 r,w=roots_jacobi(56,a,b)
 f=np.array([eval_jacobi(k,a,b,r)*np.sqrt(w) for k in range(40)])
 norm=np.linalg.norm(f,axis=1)
 f/=norm[:,None]
 l=np.arange(40)+m
 mat=np.diag(l*(l+1))+(f*(2*s*c*r-c*c*r*r))@f.T
 vec=np.linalg.eigh(mat)[1][:,0]
 return (1-x)**a*(1+x)**b*np.dot(vec,eval_jacobi(np.arange(40),a,b,x)/norm)**2
pts={}
for l in sys.stdin:
 if l.startswith('POINT '):
  _,j,M,C,k,y=l.split()
  pts[int(j),int(M),int(C),int(k)]=float(y)
assert len(pts)==60
err=err_pair=0
for (j,M,C,k),y in pts.items():
 a=squares(j/2,M/2,C/10,k/8)
 b=squares(-j/2,M/2,C/10,k/8)
 err=max(err,abs(y-a),abs(pts[j,M,C,-k]-b))
 err_pair=max(err_pair,abs(y+pts[j,M,C,-k]-a-b))
 if k==8:
  assert y==0 and (pts[j,M,C,-k]>0)==(j==M)
 if k==0:assert abs(a-b)<1e-11
print('60 points, 120 signed squares, max abs component and pair differences',err,err_pair)
assert max(err,err_pair)<1e-11
print('CHANNELS PASS')
