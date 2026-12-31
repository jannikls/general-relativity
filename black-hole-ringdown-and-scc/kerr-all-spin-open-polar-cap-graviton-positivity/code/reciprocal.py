"""Independent reciprocal-radius certificate. All radii are complex except the deformed integral."""
from flint import acb, arb, ctx
import sys
ctx.prec=int(sys.argv[1])
def require(ok,where):
 if not ok: raise ArithmeticError(where)
def I(l,h,n=1):return arb(l).union(arb(h))/n
i=acb(0,1)
a2=I(0,1,400); z=I(0,3,250); q=I(0,3,10); j=I(0,1,48)
outer=1+(1-a2).sqrt()
v=1+i
# w1=x^2 R(x). Use explicit polynomials after clearing all rational denominators.
def data(x):
 P=1+a2*x*x
 H=1+(a2-z)*x*x
 N=q*P**2+6*i*z*x*P+3*j*(a2*x*x*P-2*x)
 D=2*i*H*P**2+j*x*P*(12*x-(4+2*x)*P)
 dP=2*a2*x
 N1=2*q*P*dP+6*i*z*(P+x*dP)+3*j*(a2*x*(2*P+x*dP)-2)
 D1=4*i*P*((a2-z)*x*P+H*dP)+j*((P+x*dP)*(12*x-(4+2*x)*P)+x*P*(12-2*P-(4+2*x)*dP))
 require(abs(D)>0,'R denominator')
 R=N/D
 return P,H,R,(N1-D1*R)/D
def check(x,dr,spiral):
 global barrier,decay
 P,H,R,dR=data(x)
 # dr/ds either (1+i)(r-r+) or 1+i. Cancel Delta before evaluation.
 m=v/(x*(1-x*(2-outer))) if spiral else v/(P-2*x)
 positive=(2*H*m).imag
 correction=(2*x*(1-x)*m-4*x*dr/P).real
 decayHere=(positive-j*correction).lower()
 require(decayHere>0,'damping')
 decay=min(decay,decayHere)
 f=abs(dr)*abs(P)*abs(x)*(abs(x)*(abs(R)+1/(20*abs(P)))**2+abs(2*R+x*dR))
 b=(j*f/decayHere).upper()
 require(b<arb(1)/20,'radius')
 barrier=max(b,barrier)
 return abs(P)
barrier=arb(0);decay=arb(100);length=arb(0)
# Spiral uses a different truncation and mesh. Cover entire omitted disk.
n=3072
rad=2*arb(-24).exp()
box=(-rad).union(rad)
xx=1/(outer+acb(box,box))
p=check(xx,v*acb(box,box),True)
length=(rad*abs(v)*abs(xx)**2/p).upper()
for k in range(-n,0):
 e=2*(v*I(k,k+1,n//24)).exp()
 x=1/(outer+e)
 length+=(abs(v*e)*abs(x)**2/check(x,v*e,True)/(n//24)).upper()
print('spiral',barrier.str(14),length.str(14),decay.str(14))
# t=4/(4+s), including t=0. (t*r)^-1 stays bounded.
n=4096
for k in range(n):
 t=I(k,k+1,n)
 u=1/(4*v+t*(outer+2-4*v))
 length+=(4*abs(v)*abs(u)**2/check(t*u,v,False)/n).upper()
print('with ray',barrier.str(14),length.str(14),decay.str(14))
# integrate Re R on real x directly
J=arb(0); stop=(1/outer).upper()
for k in range(n):
 x=I(k,k+1,n)*stop
 J+=(max(arb(0),data(acb(x))[2].real.upper())*stop/n).upper()
logbound=(J+length*barrier).upper()
gam=((-2*logbound).exp()*36864/36865).lower()
print('precision',ctx.prec,'real',J.str(16),'log F',logbound.str(16),'Gamma',gam.str(16))
require(logbound<arb('0.006062') and gam>arb('0.9879'),'transmission')
print('reciprocal certificate PASS')
