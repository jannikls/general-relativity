if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Differential-operator checks in independent generic variables, including
the pre-conjugation spin factors. Uses no archive code or computed data."""
from sympy import symbols, I, together, cancel, diff, Matrix, Rational, eye
def zero(expr,tag):
    if cancel(together(expr))!=0: raise ArithmeticError(tag)
    print(tag,'exact')
r,x,Q,a,m,w,L=symbols('r x Q a m w L')
D=1-Q**2
b=2*Q/D
C=3/(2*Q)
beta=b*Q
y=x+2
t=y+beta
Delta=r**2-2*r+a**2+Q**2
for e in [-1,1]:
    A=I*C-e*b*w*(r-Q**2)
    B=(1+3*e)*(r-1)+2*I*(w*(r**2+a**2+beta*Delta)-a*m)
    # Radial operator first expanded in increasing right-derivative order.
    terms=[B.diff(r,2)-(3*A-I*e*L)*A.diff(r),
           Delta.diff(r,2)+2*B.diff(r)-A**2-L**2, 2*Delta.diff(r)+B, Delta]
    adj=0
    for degree,c in enumerate(terms):
        for j in range(degree):c=-diff(c,r)-I*w*t*c
        adj+=c
    # Gauge log derivative in x. Keep divergence in P, W separately.
    v=I*w*(r-1-2/x)
    W=y**(-3*e)/t
    P=x*y*W
    def dX(g):return g.diff(x)+v*g
    target=w*w*(y**3/x-Q**2*y*y-a*a*t*(x-beta))-2*a*m*t*w-L**2+C**2+b*(L-e*C)/t
    zero(adj+I*w*t*(dX(P*v)/W+target),'kernel eps '+str(e))
    # For arbitrary positive normalization N eliminate its logarithmic derivative.
    N,Np=symbols('N Np')
    g=W.diff(x)/(2*W)
    speed2=x*y/N
    w0=((x*y).diff(x)/(x*y)+Np/N)/4
    dspeed2=diff(speed2,x)+diff(speed2,N)*Np
    correction=N*(speed2*(g.diff(x)+g**2+2*w0*g)+dspeed2*g/2)+e*C*b/t
    z=symbols('z')
    p=(2*z**2*x**3+7*z*x**2+(3-z)**2*x-4*z)/(y*(2+z*x)**2)
    zero(correction-p.subs(z,D),'arbitrary normalizer spin '+str(e))
# Bare virial identity with generic jets. The Wronskian follows by polarization.
f,g,h,j,t,u,v,p,q,V,J,S,T=symbols('f f1 f2 f3 h h1 h2 U U1 V V1 S W')
cur=f*(q*q+(T-V)*p*p)+(g+t)*p*q-(h+u)*p*p/2
flow={f:g,g:h,h:j,t:u,u:v,p:q,q:S-(T-V)*p,V:J}
der=sum(diff(cur,k)*y for k,y in flow.items())
zero(der-(2*g+t)*q*q-(-f*J+t*(V-T)-(j+v)/2)*p*p-S*(2*f*q+(g+t)*p),'forced virial')
# Companion tests reduced algebraically using independent symbols.
X,K,N,F,T,U,S,G,l,k,e,x,q=symbols('X K N F T U S G ell k e x q')
R=x+X
a=(x-X)*l/(k*R**2)
dx=(x-X)*F/X**2
A=a*dx/N**2
J=-2*a*(T*dx+(1-q)*x*N)/(T**2*N**2)
b=((1-1/e)*(U-Rational(3,2))-3/e)*A+q*J
den=k*R**2*S*T**3*N**4
rr=((e-1)*(2*U-3)-6)*dx*T*T-4*e*q*(T*dx+(1-q)*x*N)
rp=rr+2*(2*U+3)*dx*T*T
zero(b*(b+2*A*(U+Rational(3,2))/e)-a**2*rr*rp/(4*e**2*T**4*N**4),'vertex gate')
cost=16*e*q*F*T*G-X**2*S*l*N**2*rr**2
zero(4*A*q*G/(e*den)-b*b-cost*(x-X)**2*l/(4*e**2*k**2*R**4*T**4*N**6*X**2*S),'cleared discriminant')
zero(F*T*den*q*(J+2*A/T)**2/(4*A)-q*l*S*X**2*(1-q)**2*x*x*N**4,'base loss')
# Angular matrix linear in z in real components. Parametrize by d to eliminate the charge radical.
d,s,c,j=symbols('d s c j')
Q=3*d/(4-d*d)
b=2*Q/(1-Q**2)
l=1+b*Q
C=3/(2*Q)
T=(3*c/2+j)/s
static=Matrix([[-C-d/2,-T],[-T,C-d/2]])
freq=Matrix([[-b*c,l*s],[l*s,b*c]])
dirac=Matrix([[0,-1],[1,0]])
h=6*d*d/(16-d*d)
A=static*freq+freq*static+dirac*(freq.diff(s)*c-freq.diff(c)*s)+2*l*j*eye(2)
B=Matrix([[(2+h)*c,d*(2+h)*s/4],[d*(2+h)*s/4,(4-h)*c]])
for i,v in enumerate(list(A-B)):zero(v,'all-m linear matrix '+str(i))
