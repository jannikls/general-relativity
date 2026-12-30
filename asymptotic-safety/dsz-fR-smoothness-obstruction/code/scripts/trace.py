"""Exploratory SciPy continuation. No interval claims. Prints the CSV to stdout."""
import numpy as np
from scipy.integrate import solve_ivp
def model(r,y):
 h,p,q=y[:3]
 a=3+r/2;b=3-5*r/2;d=9*(r-2)**2/4
 f=5*(r+3)*(63+r*(27-r))/1728;g=5*r*(r+3)*(6-r)*(2*r+3)/1728
 l=(21+r)/192;m=(756-r*(312+41*r))/1536
 T=3*h+a*p;S=2*h+b*p+d*q
 k=(r-6)*r*(13*r-18)/768
 ratio=(f*p-g*q)/T;B=4*h-2*r*p-ratio
 return (l*p+m*q-S*B)/k,np.array([-2*B-S*(4+3*ratio/T),l-b*B+S*(2*r+(f-a*ratio)/T),m-d*B-S*g/T])/k,T,S
def init(h,p):
 P=4*h-35*p/(192*(h+p))
 return (P*(2*h+3*p)-7*p/64)/(63/128-9*P)
from scipy.optimize import root
a=18/13
def rhs(r,y):return [y[1],y[2],model(r,y)[0]]
def seed(h,p,dir):
 d=.00025*dir
 def B(t,v):
  r=a+t
  return model(r,v)[0]*(13*r-18)*1/13 if abs(t)>1e-14 else model(r+1j*1e-30,v)[0]*(13j*1e-30)/13
 q=0
 f0=B(0,[h,p,0]).real; f1=B(0,[h,p,1]).real; f2=B(0,[h,p,-1]).real
 C=(f1+f2)/2-f0;b=(f1-f2)/2
 q=(-b+np.sqrt(b*b-4*f0*C))/(2*C);lam=b+2*q*C
 def jet(t,z,w=0,u=0):return [h+t*(p+t*(q/2+t*(z/6+t*w/12))),p+t*(q+t*(z/2+t*(w/3+t*u/4))),q+t*(z+t*(w+t*u))]
 e=.000025

 def K(x,z,w=0):return B(x,jet(x,z,w))
 def diff(x):return (K(x,0)-K(-x,0))/(2*x*(1-lam))
 z=(4*diff(e)-diff(2*e))/3
 w=(K(e,z)+K(-e,z))/(2*e**2*(2-lam))
 u=(K(e,z,w)-K(-e,z,w)-2*e*z)/(2*e**3*(3-lam))
 return jet(d,z,w,u),lam
def branch(x,P):
 h,H,p=x
 v=init(h,P)
 j=solve_ivp(rhs,[1e-7,1.25],[h+1e-7*P,P+1e-7*v,v],method='DOP853',rtol=2e-10,atol=1e-12)
 g,lam=seed(H,p,-1)
 k=solve_ivp(rhs,[a-.00025,1.25],g,method='DOP853',rtol=2e-10,atol=1e-12)
 if not (j.success and k.success):raise ArithmeticError("seam integration")
 return j.y[:,-1]-k.y[:,-1]


def observe(x,P):
 h,H,p=x
 v=P*np.pi**2
 lm=3.5-64*(4*h-35*v/(192*(h+v)))
 g,lam=seed(H,p,1)
 def stop(r,y):
  return 3*y[0]+(3+r/2)*y[1]+1.e-8
 stop.terminal=True
 sol=solve_ivp(rhs,[a+.00025,3],g,method='DOP853',rtol=1.e-10,atol=1e-12,events=stop)
 if sol.status!=1: raise ArithmeticError("missed T event")
 R=sol.t[-1]
 D=9*(R-2)**2/4
 Q=(17*R/6-1)/D
 b=D*5*(R+3)*(R*(6-R)*(2*R+3)*Q-63-R*(27-R))/1728/(R*(6-R)*(13*R-18)/768*((7+(R+6)*Q)/2))
 return P,h/np.pi**2,lm,lam,R,b

def trace(slopes):
 x=np.array([.2684807216109,-.175126702057,-.3659706640034])
 data=[]
 for i,P in enumerate(slopes):
  if i>1:x=x+der*(P-last)
  result=root(branch,x,args=(P*np.pi**2,),tol=1e-9)
  if max(abs(result.fun))>1.e-7: raise ArithmeticError("large mismatch")
  y=result.x
  if i:der=(y-prev)/(P-last)
  data.append(observe(y,P))
  prev=x=y
  last=P
 return data,x

def slope(h,lm):
 d=4*h-(3.5-lm)/64
 return 192*h*d/(35-192*d)

if __name__=="__main__":
 print("phi_prime,phi,lambda0,lambda_a,r_stop,beta_at_stop")
 lower,_=trace([i/100000 for i in range(-3640,-6091,-25)])
 upper,x=trace([i/100000 for i in range(-3640,-3139,10)])
 rows=lower[::-1]+upper[1:]
 for lm in [-.9,-.8,-.7,-.6,-.5,-.4,-.3,-.25,-.2,-.18,-.16,-.14,-.13,-.12,-.1,-.08,-.06,-.04,-.03,-.02,-.01,-.005,-.002,-.001]:
  result=root(lambda y:branch(y,slope(y[0],lm)),x,tol=1e-8,options={'eps':1e-12})
  if max(abs(result.fun))>1.e-6: raise ArithmeticError("large mismatch at turn")
  x=result.x
  rows.append(observe(x,slope(x[0],lm)/np.pi**2))
 for row in rows:
  print(",".join("%.11g"%v for v in row))
