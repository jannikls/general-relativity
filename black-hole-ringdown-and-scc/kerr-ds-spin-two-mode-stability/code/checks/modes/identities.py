"""Exact rational identities used in the proof."""
from sympy import symbols, diff, factor, Rational as R, I, Matrix, sqrt, prod, Function, eye

def ck(name,z):
    if factor(z)!=0:
        raise ArithmeticError((name,factor(z)))
    print("ok",name)

x,c,h,r,X,W=symbols('x c h r X W')
d=1+x+c
N=(c+d)*(1-x)
D0=c*c+1+x*x+c+x+x*c
u=(x+d)*(c-1)
def res(t):
    return -((t*t+h)*r-h*X)/prod(t-j for j in (-d,x,1,c) if j!=t)
e,f=res(x),res(-d)
A=res(1)+e
G=e*N+u*A
b=1+x+2*d
F=d*(2*x+d+x*d)-b*h
ck('residue sum',e+f+res(1)+res(c))
ck('G',G-(b*h*X+F*r)/((1+d)*(x+d)))
ck('A threshold',A.subs(r,2*h*X/(c*d-x+2*h)))
ck('B threshold',(e+res(c)).subs(r,2*h*X/(d-x*c+2*h)))
ck('NZ',N+u-(1+d)*(c-x))
ck('2D0',2*D0-N-2*u-3*(1+x)**2)
ck('F',F+b*(1+h)-(1+x)*(1+d)**2)

y,Z,A,B,L,n,g=symbols('y Z A B L n g')
z=Z/y
P=(z-1)*(Z-z)
p=(y-1)*(Z-y)
mu=y*p
j0,j1,j2=symbols('j0 j1 j2')
def deriv(t):
    return diff(t,y)+j1*diff(t,j0)+j2*diff(t,j1)
v=sqrt(y)*j0
R0=n*L-5*(2*Z-1)/4
pot=(Z-1)*(A**2/(z-1)+B**2/(Z-z))-R(1,4)-g**2-R0/z-15*Z*(z-1)/(4*z**2)
q=Z*A*(y-1)+B*(Z-y)
V=Z*(g**2-(A-B)**2)/y+n*L+Z+1-3*y
ck('inverted radial equation',Z/y**R(3,2)*(deriv(P*deriv(v)/diff(z,y))/diff(z,y)+pot*v)
   -deriv(mu*j1)-(q*q/mu-V)*j0)
o,k,Q,U,B0=symbols('o k Q U B0')
a=o-1
l=y-o
w=Z-y
H=2*mu-l*diff(mu,y)
ck('right kinetic',H-w*(2*a*y+l)-l*y*(y-1))
qt=Q*l*(1+k*w)
Vt=U/y+B0-3*y+Q**2*l**2*k*(2+k*w)/(y*(y-1))
gg=l*(2+4*a+l-5*w)-diff(mu,y).subs(y,o)
P1=y**2*(gg*k-3*l)/(l*(1+k*w))
P2=k*l*((2*a*y+l)*(2+k*w)-k*l*y*(y-1))/(y-1)**2
ck('right zero order',(qt*diff(Vt,y)-Q*k*diff(mu,y))*y**2/qt-(-U+P1+Q**2*P2))

z,t0,t2,y2,y4,beta=symbols('z t0 t2 y2 y4 beta')
Y=1+beta*z+y2*z**2+y4*z**4
T=t0+t2*z*z
def J(s,h):
    return Y*diff(h,z,2)+((1-s)*diff(Y,z)-2*T)*diff(h,z)+((2*s-1)*diff(T,z)+(3-s)*diff(Y,z,2)/2)*h
j=1+z+z**2+z**3
M=Matrix(4,4,lambda i,k:J(2,z**k).expand().coeff(z,i))
ck('invariant cubics',J(2,j)-sum((M*Matrix([1]*4))[k]*z**k for k in range(4)))
v=Function('v')(z)
ck('intertwining',diff(J(2,v),z,4)-J(-2,diff(v,z,4)))
det=(M+L*eye(4)).det(method='berkowitz').expand()
ck('radial correction',det-det.subs(beta,0)+36*t2**2*beta**2)
ck('sign reversal',det-det.subs({t0:-t0,t2:-t2}))

# If f=exp(int R) hypergeom(a,b;d;Y), cancel the two independent jets.
t,s,m,om,K,ell=symbols('t s m om K ell')
def gauss(name,P,q,L,Y,R0,a,b,d):
    pp=diff(P,t)
    term=-(I*q+s*pp/2)**2/P+2*s*I*diff(q,t)+3*diff(pp,t)/2-L
    dy=diff(Y,t)
    scale=P*dy**2/(Y*(1-Y))
    parts=[P*(diff(R0,t)+R0**2)+pp*R0+term+scale*a*b,
           P*(diff(dy,t)+2*dy*R0)+pp*dy-scale*(d-(1+a+b)*Y)]
    for i,part in enumerate(parts):
        for ss in [-2,2]:
            ck(name+' '+str((i,ss)),part.subs(s,ss))
L0=ell*(ell+1)-1
gauss('static',t*(1+t),-m,L0,-t,(I*m-s/2)/t+(-I*m-s/2)/(1+t),
      -ell-s,ell+1-s,1-s+2*I*m)
Y=(1-t)/(1+t)
gauss('far',t*t*(1-t*t),om*t*t,L0,Y,-1/(1+t)-ell*diff(Y,t)/(1-Y)
      +(s-I*om)*diff(Y,t)/(2*Y),ell+1+s,ell+1-I*om,1+s-I*om)
chi=symbols('chi')
gauss('throat',t*(1+t),n+K*t,chi**2-R(5,4)+K**2,-t,
      (-s/2-I*n)/t+(-s/2+I*(n-K))/(1+t),
      R(1,2)-s-I*K-chi,R(1,2)-s-I*K+chi,1-s-2*I*n)
for ss in [-2,2]:
    c0=1-ss-2*I*n
    a0=R(1,2)-2*I*n+I*L/(2*K)
    Y=-2*I*K*t
    r=(-I*n-R(ss,2))/t+I*K
    pot=-(I*(n+K*t)+R(ss,2))**2/t+2*ss*I*K-L
    ck('apex value '+str(ss),t*(diff(r,t)+r**2)+r+pot+diff(Y,t)*a0)
    ck('apex slope '+str(ss),2*t*r+1-(c0-Y))
print('PASS')
