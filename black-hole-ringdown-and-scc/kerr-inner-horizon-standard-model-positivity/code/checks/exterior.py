"""Independent high-precision exterior diagnostic. Asymptotic truncation is NOT interval validated."""
if not __debug__:raise SystemExit('assertions needed')
from mpmath import mp
import re
mp.dps=75
i=mp.j
# horizon ingoing wave Y=e^{-i integral K/Delta}u, u(r+)=1.
def wave(R):
 r=rp
 val=mp.mpf(1)
 while r<R:
  delta=(r-rp)*(r-rm)
  D=2*(r-1)
  K=w*r*r+k0
  b0=(1-s)*D-2*i*K
  b1=2*(1-s)-4*i*w*r
  c0=2*i*w*r*(j-1)-Q+s*(s-1)
  dr=min(R-r,(r-rm if r==rp else r-rp)*mp.mpf('.29'),3/w)
  a=[val]
  if r!=rp:a.append(der)
  for n in range(0 if r==rp else 1,124):
   u=(n*(n-1)+b1*n+c0)*a[n]
   if n:u+=2*i*w*(j-n)*a[n-1]
   if r==rp: a.append(-u/((n+1)*(D*n+b0)))
   else:
    # zero coefficient of x^(n-1), with the original second derivative
    u=((n-1)*(n-2)+b1*(n-1)+c0)*a[n-1]
    if n>=2:u+=2*i*w*(j-n+1)*a[n-2]
    a.append(-(u+n*(D*(n-1)+b0)*a[n])/(delta*n*(n+1)))
  val,der=mp.polyval(a[::-1],dr,derivative=True)
  r+=dr
 return val,der
def jost(r,sign):
 S=sign*s;W=sign*w;K0=sign*k0
 l=sign*j-1
 a=[mp.mpf(1)]
 for k in range(1,int(2*r*w)):
  n=l-k+1
  v=(n*(n+1-2*S)-Q+S*(S-1))*a[k-1]
  n+=1
  if k>=2:v-=2*n*(n-S+i*K0)*a[k-2]
  n+=1
  if k>=3:v+=A*A*n*(n-1)*a[k-3]
  a.append(-v/(2*i*W*k))
 val,dv=mp.polyval(a[::-1],1/r,derivative=True)
 dv=(l*val-dv/r)*r**(l-1);val*=r**l
 if sign<0:
  delta=(r-rp)*(r-rm)
  dv+=(s*2*(r-1)+2*i*(w*r*r+k0))*val/delta
  val*=delta**s;dv*=delta**s # unit phase cancels from both squared moduli
 return val,dv
def scatter(r):
 val,der=wave(r)
 a,b=jost(r,1);c,d=jost(r,-1)
 inc=(val*d-der*c)/(a*d-b*c)
 out=(a*der-b*val)/(a*d-b*c)
 J=(w/(rp-1))**(j-1)
 if j>=2:J/=L
 if j==4:J/=1+L*L
 return J/abs(inc)**2,(2*w)**(2*j)/F*abs(out/inc)**2
z=mp.mpf(4);A=2*z/(1+z*z);rp=2-2/(1+z*z);rm=2-rp;kap=(z*z-1)/4
for line in open('raw.log'):
 if ' z 4.00000 ' not in line:continue
 j,M=map(int,[line.split()[1],line.split()[3]])
 if M!=j:continue
 s=m=mp.mpf(j)/2
 def get(name):return mp.mpf(re.search(' '+name+r' \[?([0-9e+.\-]+)',line)[1])
 w=min([m/(4*z),m*z/2-kap/8,m*z/2+kap/7],key=lambda x:abs(x-get('w')))
 E=get('E');Q=E+(A*w)**2-2*m*A*w;k0=A*A*w-A*m
 t=(w-m*z/2)/kap;L=t+4*w
 # Polynomial determinant of the gauged equation in the global monomial basis.
 mat=mp.matrix(j)
 for k in range(j):
  mat[k,k]=Q-s*(s-1)-k*(k+1-2*s)
  if k:mat[k-1,k]=2*k*(k-s+i*k0)
  if k>1:mat[k-2,k]=-A*A*k*(k-1)
  if k+1<j:mat[k+1,k]=2*i*w*(k+1-j)
 F=mp.re(mp.det(mat))
 g1,r1=scatter(32/w);g2,r2=scatter(40/w)
 err=max(abs(g2-g1),abs(r2-r1),abs(1-g1-r1),abs(1-g2-r2))
 print('j',j,'omega',mp.nstr(w,12),'Gamma',mp.nstr(g2,18),'R',mp.nstr(r2,18),'max drift or current error',mp.nstr(err,6),flush=True)
 assert err<mp.mpf('1e-14') and r2>0 and (g2<0)==(j!=1 and L<0)
 assert (g2*get(r't\(n-y\)')>0) if L<0 else True
print('EXTERIOR PASS')
