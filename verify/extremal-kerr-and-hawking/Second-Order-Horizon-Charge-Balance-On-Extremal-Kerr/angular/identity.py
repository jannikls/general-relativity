"""Exact horizon algebra supplement to the full 4D calculation."""
import sympy as s
u,m,E=s.symbols('u m E',real=True)
i=s.I
z=1-i*u
t=1+i*u
Q=1-u**2
W=s.sqrt(Q/2)
sig=z*t
be=u/(4*W*t)
pi=i*W/z**2
al=pi-u/(4*W*z)
ta=-i*W/sig
def D(f,j=m):return -Q*f.diff(u)+(2*u-j*sig/2)*f
def d(f,j=m):return (-W*f.diff(u)-j*sig*f/(4*W))/t
def db(f,j=m):return (-W*f.diff(u)+j*sig*f/(4*W))/z
def H(f,j=m):return -(Q*f.diff(u)).diff(u)+((j-2*u)**2/Q+4-2*j*u-j**2*u**2/4)*f
def star(j):return 2+3*j*j/4-3*i*j
def check(*expr):
    for f in expr:
        q=s.cancel(f)
        if q!=0:raise ValueError(s.factor(q))
L=s.Function('L')(u)
Y=-D(L)/(2*W)
P=s.cancel(db(Y)+(2*al+4*pi)*Y+3*t*L/z**3)
check(Y+d(t*L)+(4*be+i*W/t**2)*t*L,2*z**4*P-H(z**3*L)+star(m)*z**3*L)
print('Codazzi and first Bianchi transport, arbitrary m PASS')
A=s.Function('A')(u)
rad=-sig/2*(d(A/(2*z))+(4*be-ta)*A/(2*z))
check(rad+D(A)/(8*W))
R=(E-star(m))*L+6*i*(Q*L.diff(u)-u*L)/z+6*Q*L/z**2
check(H(z**3*L)-star(m)*z**3*L-z**3*R-z**3*(H(L)-E*L))
C=z**2*(E-star(m))*L+6*i*z*(Q*L.diff(u)-u*L)+6*Q*L
check(z**3*D(R)-z*D(C)+2*i*Q*C,z**4*D(L/z**3)-z*D(L)+3*i*Q*L)
print('radial Bianchi and both polynomial reductions PASS')
def avg(p):return s.integrate(s.cancel(p).expand(),(u,-1,1))
x=Q
a=D(x,0)
B=5*s.sqrt(15)/32*avg(t*z**5*a*a+Q**2*z**3*(4*t-z)*x*x)/avg(x*x)
Y0=-a/(2*W)
p0=s.cancel(db(Y0,0)+(2*al+4*pi)*Y0+3*t*x/z**3)
r0=-sig/2*(d(p0,0)+(4*be-ta)*p0)
cor=s.sqrt(15)/12*avg(Q*z**7*Y0*r0)/avg(x*x)
check(315*cor+11*B)
print('ell=2 m=0',B,cor,s.cancel(cor/B),'PASS')
# Screen and normal in the old tetrad. Check normalization with the perturbed metric.
p,j,k,b,c,S,T,e=s.symbols('p j k b c S T e')
eta=s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,1,0]])
F=s.Matrix([[0,0,0,0],[p,0,j,k],[0,0,0,b],[0,0,c,0]])
h=-(F*eta+eta*F.T)
V=s.Matrix([S*T,1,T,S])+e*s.Matrix([p+c*S*S+b*T*T,0,j+2*c*S,k+2*b*T])
for a in [V,s.Matrix([S,0,1,0]),s.Matrix([T,0,0,1]),s.Matrix([1,0,0,0])]:
    check((a.T*(eta+e*h)*V)[0].expand().coeff(e,1))
print('first variation of null normal and orthogonality PASS')
