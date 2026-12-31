"""Generate candidate coefficients only. No floating point hypothesis enters verification."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import lstsq
import sys
a=1/3; b=1-a*a; c=(1-a)**2
def grid(n):
    x,g=leggauss(n); x=(x+1)/2;g/=2
    r,v=[f.ravel() for f in np.meshgrid(x,x)]
    for l in (-a,1-a):
        for u,z in [(r,r*v),(r*v,r)]:
            yield 1-u*u,a+l*z,2*u*r*abs(l)*np.outer(g,g).ravel()
w,y,wt=[np.hstack(i) for i in zip(*grid(37))]
s=w*w;t=y*y;h=1-t;A=np.sqrt((w*y+a)**2+b*(1-s));B=np.sqrt((w*y-a)**2+b*(1-s))
U=(A+B)/2;D=A*B;q=a*a*s*t/U**2;Z=1-q;p=b/(1+U)/Z;C=(1+U)**2*Z
DU=-2*U*(s*s*(t-b)+3*s*t-q*(s+3))
FS=2*s*(1-s)*((t-b)-a*a*t/U**2)
FT=2*s*h*(1-a*a/U**2)
FU=s/2*(D*(a*a+s*(b-t))+(1-s)*(s*(t-b)**2-a*a*t)+h*(s*t-a*a))
for alt in (0,1):
 V=p*(1+3*U+(3+U)*q)+(-2*c+c*c*s*h/C if alt else -c)
 G=D+s*h*V/4
 V0=2*b+(-2*c if alt else -c); base=-(2+V0)/6
 R0=D*V0-V*(1+s*base)
 wt0=np.sqrt(wt*h**3/(4*D*G*s))
 for N in map(int,sys.argv[1:]):
    keys=[]; mat=[]
    for i in range(1,N+1):
     for j in range(N+1-i):
      for k in range(min(4,N+1-i-j)):
        f=s**i*t**j*U**k
        r=f*(D*(2*i*(2*i-1)-2*i*(2*i+1)*s+2*j*(2*j-1)/t-2*j*(2*j+5)-6)-s*V+k*(DU/U+2*i*FS+2*j*FT+(k-1)*FU/U**2))
        mat.append(r*wt0);keys.append((i,j,k))
    mat=np.array(mat).T
    v,_,rank,_=lstsq(mat,-R0*wt0,cond=1e-14)
    print(alt,N,len(keys),rank,max(abs(v)),.375*np.linalg.norm(mat@v+R0*wt0)**2,flush=True)
    with open('trial%d_%d.dat'%(alt,N),'w') as f:
        for (i,j,k),z in zip(keys,v): print(i,j,k,round(z*10**17),file=f)
