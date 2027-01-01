"""Independent symbolic and inverse checks, with explicit exceptions in all modes."""
import sympy as s
import mpmath as mp
from fractions import Fraction as R
x,b,t,z,v,M,xi,J,alpha,y=s.symbols('x b t z v M xi J alpha y',positive=True)
def eq(a,b,label):
    if a!=b and s.factor(a-b)!=0:raise ValueError(label,a,b)
    print('OK',label)
a2=alpha**2/(1-x)
j2=(b*x)**2*x*a2/4
m=b*(1+2*x)/4
k=-alpha**2*m*m/j2
d=-(1+3*x)/(4*x**3)
eq(k-1,d,'fixed gap')
eq(d.diff(x),3*(1+2*x)/(4*x**4),'derivative')
eq(s.limit(d,x,0,dir='+'),-s.oo,'left')
eq(s.limit(d,x,1,dir='-'),-1,'infimum of abs')
eq(k.subs(x,1-y).series(y,0,3).removeO(),-9*y/4-15*y**2/4,'expansion')
eq(-alpha**2*J*M**2/J**3,-alpha**2*M*M/J**2,'octupole')
R2=4*b*b/(1-x)
eq(64*m*m/R2,2-(1+x)*(2*x-1)**2,'fixed circle')
for f,h in [(s.Rational(1,4),-28),(s.Rational(1,2),-5),(s.Rational(2,3),-s.Rational(81,32))]:eq(d.subs(x,f),h,str(f))
eq(s.diff((1-b*x/z)/z**2,z),(3*b*x-2*z)/z**4,'angular barrier')
eq(b**2/(1-x)/(27*m*m),16/(27*(1+x*(3-4*x*x))),'tip')
eq(27*(b*x/2)**2/(27*m*m),(2*x/(1+2*x))**2,'Einstein vs Kepler')
mp.mp.dps=90
for tok in '500 32.7 16 2.4 28 14 2 85 32 3 27.3 13.6 1.9 85.1 31.9 3.1 79.2 53 225 5 4.5 2.45'.split():
    T=mp.mpf(tok)
    root=1/(2*mp.cosh(mp.acosh(2*T-1)/3)-1)
    lo=R(int(root*10**75),10**75); hi=lo+R(1,10**75)
    p=lambda u:4*R(tok)*u**3-3*u-1
    if not p(lo)<=0<p(hi):raise ValueError(tok)
    print(tok,mp.nstr(root,32),'bracket 1e-75')
p=s.Rational(1,2)
u=s.Matrix([1,1,-1,p]); w=s.Matrix([-1,1,1,p]); h=s.Matrix([1,t,s.Rational(1,3),-t/2-t**3])
S=s.Matrix([[0,0,0,1],[0,0,3*p,0],[0,-3*p,0,0],[-1,0,0,0]])
sep=-(u.dot(S*w))/u.dot(S*h)
eq((u+w).dot(S*h),0,'integrability')
eq(sep,4/(t**3-t),'distance')
def quart(H):
    V,K,L,U=H
    return ((V*L+K**2)**3-(V**2*U+3*p*V*K*L+K**3)**2)/V**2
I=quart(h)
eq(I,(3*t*t+1)**3/27,'quartic')
def weight(g):
    return s.factor(-s.diff((quart(h+y*g)/I)**(-p),y).subs(y,0)/2)
a,c=map(weight,[u,w]); m=a+c
eq(a,(-3*t*t+9*t-4)/(6*t*t+2),'weight 1')
eq(c,(3*t*t+9*t+4)/(6*t*t+2),'weight 2')
z0=(a-c)*sep/(2*m)
C=s.factor(a*(sep/2-z0)**2+c*(sep/2+z0)**2)
eq(C/sep**2,a*c/m,'centre')
eq((4*C/(m*sep**2)).subs(t,2),s.Rational(17,81),'translation')
j=(u-w).dot(S*h)*sep/4
eq(j**2,4,'current')
eq(j*j/(I*m**4),4*(3*t*t+1)/(243*t**4),'spin')
K=s.factor(-I*m*C/j**2)
eq(K,(3*t*t+1)*((3*t*t+4)**2-81*t*t)/(27*t*t*(t*t-1)**2),'sign')
eq(K.subs(t,2),-s.Rational(221,243),'K2')
eq(K.subs(t,(9+s.sqrt(33))/6).simplify(),0,'crossing')
if K.subs(t,3)<=0:raise ValueError('K3')
F=z+y*z**3/4-sep
shift=(-F.diff(y)/F.diff(z)).subs({y:0,z:sep})
eq((m*z*z/4).diff(z).subs(z,sep)*shift/(2*m**5),-(sep/m)**4/16,'midpoint')
eq((-(sep/m)**4/16).subs(t,2),-s.Rational(28561,8503056),'t=2')
u,w,S,A,B,L,H,eta=s.symbols('u w S A B L H eta')
Y=1-x
cs=(u+w)/2;ca=(u-w)/2
q=(50*(2*x*Y-1)*(cs**2+ca**2)-100*(x-Y)*cs*ca)*S+(100*(2*x*Y-1)*cs*ca-50*(x-Y)*(cs**2+ca**2))*A
eq(q*3/(128*v*eta),-75*((x*u)**2*(S+A)+(Y*w)**2*(S-A))/(64*eta*v),'aligned phase')
P=(-10*v**5*H*(3*L+1)/9-5*v**7*H*(952*eta+995)/168+5*v**8*(3*L-1)*(H*S-4*B)/9)/v**5
eq(P.subs({H:0,B:0}),0,'cap template')
eq(P.subs({H:0,B:2*(x**4+Y**4)}),s.Rational(40,9)*(x**4+Y**4)*v**3*(1-3*L),'spinless')
eq(P-(-10*H*L/3-5*v*v*H*(952*eta+995)/168+5*v**3*L*(H*S-4*B)/3),-10*H/9-5*v**3*(H*S-4*B)/9,'clock')
eq(s.Rational(16,15)*2/6*(p**4+p**4),s.Rational(2,45),'equal Kerr')
eq(A*d*d-2*B*d+H,A*(d-B/A)**2+H-B**2/A,'Fisher')
print('PASS independent formulas')
