"""Independent numerical cross-check, positive helicity, horizon series in compact coordinate.
Midpoints are used in long recurrences. This is intentionally not an enclosure."""
from flint import ctx,arb,acb
import math
ctx.prec=448
i=acb(0,1)
def angular(c,h,m,l,E,N):
 # S=exp(cx)(1+x)^u (1-x)^v times an analytic series in 1+x.
 u=abs(m-h)/2;v=abs(m+h)/2;b=u+v;k=int(l-b)
 def coeff(j):
  return -2*(j+1)*(j+2*u+1), (j+b)*(j+b+1)-h*(h+1)-c*c-2*c*(2*j+2*u+h+1),2*c*(j+b+h)
 for it in range(5):
  def det(z):
   right=0;left=0
   for j in range(N,k,-1):
    a,d,f=coeff(j);right=-f/(d-z+a*right)
   for j in range(k):
    a,d,f=coeff(j);left=-a/(d-z+f*left)
   a,d,f=coeff(k);return d-z+a*right+f*left
  dr=arb('1e-44');E=(E-det(E)*dr/(det(E+dr)-det(E))).mid()
 return E
def leaver(a,h,l,m,w,E,U):
 q=(1-a*a).sqrt();p=1+q;d=2*q;c=a*w;k=2*p*w-a*m;lam=E+c*c-2*m*c
 # compactified regular equation for spin +h
 P=1-h-2*i*k/d;B=-2-2*i*(2*p*w-2*k/d);C=1+h-2*i*(k/d-2*p*w+d*w)
 v=(4*h-2)*i*w*p-lam-2*h;v1=(4*h-2)*i*w*d-v
 R=arb(U)/w;z=(R-p)/(R-p+d);N=math.ceil(12500/float(d*w))
 z1=z;z2=z*z;z3=z*z*z
 f=acb(1);b=acb(0);g=acb(0);y=f;t=acb(0)
 for n in range(N):
  u=(n*(-3*(n-1)+B-P)+v)*f*z1
  u+=((n-1)*(3*(n-2)+C-B)+v1)*b*z2
  u-=(n-2)*(n-3+C)*g*z3
  f,b,g=(-u/((n+1)*(n+P))).mid(),f,b
  y+=f;t+=(n+1)*f
 yp=t*(1-z)**2/(d*z)
 # Independent opposite-helicity Jost matching in powers of 1/r
 b=-2*h-1;H=lam+2*h;A=[acb(1)];Y=acb(1);D=acb(b)
 for n in range(2*U-1):
  r=b-n
  val=(r*(r+1+2*h)-H+2*h)*A[n]
  if n:val-=2*(r+1)*(r+1+h+i*(w*a*a-a*m))*A[n-1]/R
  if n>=2:val+=(r+2)*(r+1)*a*a*A[n-2]/(R*R)
  A.append((i*val/(2*U*(n+1))).mid())
  Y+=A[-1];D+=(r-1)*A[-1]
 Y=Y.conjugate()*R**b;D=D.conjugate()*R**(b-1)
 delta=(R-p)*(R-p+d)
 inc=(delta*(y*D-yp*Y)+(2*i*((R*R+a*a)*w-a*m)+2*h*(R-1))*y*Y)/(2*i*w)
 factor=[k/w,arb(1),w/k,None,4*w**3/(k*(d*d+4*k*k))][int(2*h)]
 return (factor/abs(inc.mid())**2).mid()
for row in open('evidence/darwin.point.512'):
 pars,e,g,*_=row.split('\t');a,h,l,m,w=map(arb,pars.split());h,l,m=map(float,(h,l,m))
 E=angular(a*w,h,m,l,arb(e).mid(),66)
 E2=angular(a*w,h,m,l,arb(e).mid(),90)
 u,v=[leaver(a,h,l,m,w,E,r) for r in (30,39)]
 print(pars,'angular overlaps',arb(e).overlaps(E),'delta E',float(E-E2),'Leaver Gamma',v.str(20),'fractional vs U30 %.2g vs ball midpoint %.2g'%(float(u/v-1),float(v/arb(g).mid()-1)),flush=True)
 assert abs(float(v/arb(g).mid()-1))<2e-16 and arb(e).overlaps(E)
