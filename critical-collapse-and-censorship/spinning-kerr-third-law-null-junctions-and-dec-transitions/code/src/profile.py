"""Audit the two reductions to the integrands in cert.cpp over Q(sqrt(2))."""
if not __debug__:
    raise RuntimeError("Enable assertions (no -O, -OO or PYTHONOPTIMIZE)")
import sympy as s
t,x,q,R,j,Y,S,w,z,d,L=s.symbols('t x q R j Y S w z d L')
u=x*x; b=1-t; T=t*b; Z=(1-u)/(1+u)
a=(-509077-248330*u+160814*u**2-52891*u**3+10457*u**4)/s.Integer(1000000)
da=(-248330+321628*u-158673*u**2+41828*u**3)/s.Integer(1000000)
def check(name,v):
    assert s.cancel(v)==0,name
    print('PASS',name)
def P(n):return (1-b**n)/t
l=s.Rational(1,100)+t*(1-b**60)
r0=s.Rational(10001,10000)
C=(s.sqrt(2)-r0)*15/8
r=r0+C*(t-2*t**3/3+t**5/5)
f=t*(2-t)-2*t*b**60
g=t*t*(3-2*t)
y=1-b**21*(1+21*t)
check('L derivative',l.diff(t)-t*(P(60)+60*b**59))
check('R derivative',r.diff(t)-C*(1-t*t)**2)
check('factored focusing',l*(-r.diff(t,2))+l.diff(t)*r.diff(t)-C*T*(4*(1+t)*l+b*(1+t)**2*(P(60)+60*b**59)))
check('s derivative',f.diff(t)-T*2*(P(58)+61*b**58))
check('j derivative',g.diff(t)-6*T)
check('Y derivative',y.diff(t)-462*T*b**19)
for label,F,initial,final in [('R',r,r0,s.sqrt(2)),('s',f,0,1),('j',g,0,1),('Y',y,0,1)]:
    check(label+' endpoints',(F.subs(t,0)-initial)**2+(F.subs(t,1)-final)**2)
check('alpha derivative',a.diff(x)-2*x*da)
assert -509077+160814+10457<0
U=x*(3+u)/(1+u)**2; h=(1-u)*(1+S*Z); V=U*(1-u)
check('U_x',V.diff(x)-(3-15*u-3*u*u-u**3)/(1+u)**3)
check('V_x',(V*Z).diff(x)-((3-15*u+5*u*u+7*u**3)*(1+u)-6*u*(3-5*u+u*u+u**3))/(1+u)**4)
check('distortion',((1-u)*Z).diff(x,2)-(2-8/(1+u)**2+32*u/(1+u)**3))
check('div shear',-h.diff(S,x)/(2*h)-U/(1+S*Z))
check('weighted divergence',(h*a*U).diff(x)-a*(V.diff(x)+S*(V*Z).diff(x))-2*u*(1-u)*(3+u)*(1+S*Z)*da/(1+u)**2)
check('pole-cancelled norm',h*U**2*w**2+16*(1-u)**2*j**2/(1+u)**4/h-
      (1-u)/(1+u)**4*((1+S*Z)*u*(3+u)**2*w**2+16*j**2/(1+S*Z)))
check('new DEC cancellation',(T/L)**2/(2*T*q/L**2)-T/(2*q))
check('report DEC cancellation',(t**3*b)**2/(2*t**6*b*q)-b/(2*q))
check('boost derivative',x/(1+u)+2*x*(-a*(3+u)/(4*(1+u)**2)-1/(2*(1+u)))+a*U/2)
check('Schwarzschild expansion',-2*(r0-2*w)/(2*C/l.subs(t,0))+(r0-2*w)*l.subs(t,0)/C)
check('bump',s.integrate(6*T,(t,0,1))-1)
Rold=1+q*(t-t**8+7*t**9/9)
check('report focus',Rold.diff(t,2)+56*q*t**6*b)
check('report shear',(6*t**5-5*t**6).diff(t)-30*t**4*b)
check('report spin',(12*t**11-11*t**12).diff(t)-132*t**10*b)
print('affine length',s.integrate(l,(t,0,1)))
