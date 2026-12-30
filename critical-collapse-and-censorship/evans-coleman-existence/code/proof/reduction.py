"""Exact rational identities for the uniform monopole exclusion."""
import os
os.environ['SYMPY_GROUND_TYPES']='python'
from sympy import symbols,Rational,S,sqrt,factor
assert __debug__
p,t,a,n=symbols('p t a n')
q=Rational(1,3)
g=1+q
d=1-a
h=d/g*(2*(1+q*a)/g-(t-1)*n)
H=(1+q*a)/d
L=t*n-3*d/2
C=(5+a)/2
A=d*((1+a/3)*t*n-3*(a+1)/2)
F=-(n*n*t*(4*a*(t-1)+36*t-20)+n*(a*(18-66*t)-66*t+18)+36*(a+1))/12
l= -S.Half-3*a/2+2*t*n/3
D=lambda f:2*l*t*f.diff(t)+A*f.diff(a)+F/(t-1)*f.diff(n)
J=d*sqrt(t)/(1-t)
G=-(3-g*t*n)-2*A/a
def eq(x,y=0):
    v=factor(x-y)
    assert v==0,v
X,Y,b=symbols('X Y b')
B=(p+1)*d
m=L-2*a
U=3-g*t*n
dy=-(1+q*a)*b-C*Y-p*d/g*X
dx=-U*(X-q*Y)+g*b+3*Y+g*dy
eq(dx-q*dy+(3*a-g*(m+2*a)+B)*(X-q*Y),-q*(a*(g*b+3*Y)+dy+B*Y))
eq(dx,-(U+p*d)*X-g*q*(a*b+L*Y))
eq(d/a*dy-A/a**2*Y,d/(g*q*a**2)*((1+q*a)*(dx+U*X)+p*d*X))
v=dy+(B+a)*Y+q*a*b
w=b+3*Y+dy
mass=w-q*t*(a*v+h*((H+q)*Y-X))
eq(g*mass,(1-t)*(dx+U*X)+(q*g*t*h-p*d*t*(1-q*a))*X-g*q*t*a*d*(p+S.Half)*Y)
print('PASS both mass equations, geometric constraint and scalar elimination')
# expansion after the exponential weight and change to acoustic distance
T=t*d/(1-t)
Z=d/sqrt(t)
K=q*g*h+p*q*a*d
f0=D(K)+(G+p*T)*K-(p+S.Half)*d*((1+q*a)*p*T+p*d)
f1=D(Z)+(G+p*T)*Z+(K-(p+S.Half)*d*(1+q*a))*J
f2=Z*J
P=(t-1)*(4*a*n*t-3*a-6*n*t+9)/(3*a*sqrt(t)*(a-1))
W=P/2-sqrt(t)/d*(q*g*h-q*a*d/2)
eq(f1,P*f2)
eq(f0,f2*(S(1)/4-p*p+D(P/2-W)/J+P*(P/2-W)-(P/2-W)**2))
N=t*n
c=(36-45*t-18*a*t-9*a*a*t+N*(12*a*a*t+9*a*(t+1)+15*t-45)
           +(1-t)*N*N*(4*a*a+8*a-10))/(18*d*d)
eq(W**2-D(W)/J-S(1)/4,(1-t)*c/t)
print('PASS prepotential and regular wave potential')
# Logarithmic derivative and cancellation of the first inverse power
V,dv,U,du,da=symbols('V V_y U U_y A_y')
a1=-(dv/2+U*V)/2
z=p+U
trial=-p-V/(2*z)+a1/z**2
der=-dv/(2*z)+V*du/(2*z**2)+da/z**2-2*a1*du/z**3
eq(der+trial**2-p**2-V,(V*(V+2*du)/4+2*U*a1+da)/z**2-(V+2*du)*a1/z**3+a1**2/z**4)
# Compare both scaled formulas at the sonic end.
def diff(f):
    return sum(f.diff(x)*dx for x,dx in zip((t,u,be,c,up,bp,cp),(1,up,bp,cp,upp,bpp,cpp)))
u,be,c,up,bp,cp,upp,bpp,cpp=symbols('u b c u1 b1 c1 u2 b2 c2')
G=(1-t)*be
v=(1-t)*c
h=(v-2*G*u)/t+4*G*up
k=-(G*diff(v)+(u-G)/t*v)/2
K=v*h/4+(2*u-G)*k+2*t*G*diff(k)
Uy=2*G*sqrt(t)*diff(u/sqrt(t))
ay=2*G*sqrt(t)*diff(k/sqrt(t))
eq(h,v/t+2*Uy)
eq(k/sqrt(t),-(G*sqrt(t)*diff(v/t)+u*v/t**Rational(3,2))/2)
eq(K,t*((v/t)*h/4+ay+2*u*k/t))
r=(u-be)/(1-t)/t
a1=-(be*cp+c*r)/2
h1=(c+2*be*(2*t*up-u))/t
eq(h,(1-t)*h1)
eq(k,(1-t)**2*a1)
eq(K,(1-t)**2*(c*h1/4+(2*u-G)*a1+2*be*t*((1-t)*diff(a1)-2*a1)))
print('PASS logarithmic derivative, centre and sonic cancellations')
