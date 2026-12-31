if not __debug__:raise SystemExit('assertions needed')
# Numerical cross-check in a Jacobi quadrature basis, independent of the tridiagonal cosine matrix.
from scipy.special import roots_jacobi,eval_jacobi
import numpy as np,re,sys
def check(s,m,c,n=38):
 u,v=abs(m+s),abs(m-s)
 x,w=roots_jacobi(n+3,u,v)
 f=np.array([eval_jacobi(k,u,v,x)*np.sqrt(w) for k in range(n)])
 f/=np.linalg.norm(f,axis=1)[:,None]
 l=np.arange(n)+max(abs(m),abs(s))
 D=np.diag(l*(l+1))+(f*(2*s*c*x-c*c*x*x))@f.T
 return np.linalg.eigvalsh(D)[0]
worst=0;cnt=0
for row in sys.stdin:
 if row.startswith('J '):
  J,M,z,w,E=[float(a) for a in re.findall(r'(?:^J| M| z| w| E) \[?([-.0-9e]+)',row)]
  c=2*z*w/(1+z*z)
  for sign in [1,-1]:
   e=check(sign*J/2,M/2,c)
   worst=max(worst,abs(e-E));cnt+=1
print('two spin weights, Jacobi diagonalizations',cnt,'max |delta E|',worst)
assert cnt==60 and worst<2e-11
