"""Independent identities. Independent rational computation, pure Python SymPy."""
import os
os.environ['SYMPY_GROUND_TYPES']='python'
from sympy import symbols, Rational, Matrix, diff, cancel, factor, expand, rem, together, sin,cos,series,limit
assert __debug__
q=Rational(1,3);g=1+q
z,a,n,s,j=symbols('z a n s j')
t=z**2;p=s-1;d=1-a;m=t*n-(3+a)/2;l=d+m-q*t*n
h=d*((3+a)/2-(t-1)*n)/g;H=(1+q*a)/d;I=3-g*t*n
A=d*((1+q*a)*t*n-3*(a+1)/2)
F=((a+1)*((66*t-18)*n-36)-4*t*n**2*((a+9)*(t-1)+4))/12
def ok(x):
    v=cancel(x)
    assert v==0,str(v)[:320]
def D(f):return z*l*diff(f,z)+A*diff(f,a)+F/(t-1)*diff(f,n)
Z=1+q*t*(2*h*H-a*a)
ok(D(h)-h*(2-g*t*n-2*q*a*t*n-2*l))
ok(D(Z)+2*q*a*t*n*Z)
ok(A+l*a+a*a*q*t*n+q*h-n+h*H)
ok(A-m+a+(l+q*a*t*n-1)*a)
ok(1+(1-l)/l+q*t*a*d/((1-q*t*a)*l)-(1-q*t*a*a)/(l*(1-q*t*a)))
print('PASS nonlinear density, mass, acceleration, mixed Hessian and polar derivative')
X,Y,b,v,Yd,bd,vd=symbols('X Y b v Yd bd vd')
w=b+3*Y+Yd; L=l+q*a*t*n
P=m*(w+(q-1)*b-2*Y)-2*(v-a*Y-q*a*b)
Q=n*(w+(1-q)*b+2*Y)-a*v+h*((H-q)*Y+q*(H-1)*b)
Y0=v-(s*d+a)*Y-q*a*b
db=(t*(Q-s*d*v-P+s*d*b)+w/q).subs(Yd,Y0)
dv=(P-s*d*b-L*v).subs(Yd,Y0)
M=Matrix([Y0,db,dv-db]).jacobian([Y,b,v])
M0=M.subs({z:0,a:-1})/2
ok((j*Matrix.eye(3)-M0).det()-j*(j+Rational(3,2))*(j+s-Rational(1,2)))
assert M0*Matrix([1,-3,2*s])==Matrix.zeros(3,1)
ok(M0.extract([0,1],[1,2]).det()+Rational(3,4))
r=-M[1,:].subs(z,1)/(2*l.subs(z,1))
tr=r[1]-r[2]
ok(tr-(d*(1-s)/l.subs(z,1)-1))
print('PASS central characteristic polynomial, rank minor, eigenvector and sound rank-one trace')
# Solve the mass pair in the frame (X,Z1) with Z1=dY/a. Eliminate Z1 before any weight.
J=d*z/(1-t)
def prime(x):return cancel(D(x)/J)
B=-I-(q*g*t*h-p*d*t*(1-q*a))/(1-t)
C=g*q*t*a*a*(p+Rational(1,2))/(1-t)
aa=cancel(B/J);bb=cancel(C/J)
cc=cancel(d*((1+q*a)*(B+I)+p*d)/(g*q*a*a*J))
dd=cancel(d*(1+q*a)*C/(g*q*a*a*J))
H1=cancel(aa+dd+prime(bb)/bb)
H0=cancel(prime(aa)+bb*cc-aa*(H1-aa))
# X'' = H1 X' + H0 X, so multiplication by exp(-integral H1/2) is canonical.
P0=(t-1)*(4*a*n*t-3*a-6*t*n+9)/(3*a*z*(a-1))
ok(H1+P0+2*I/J-2*p*z)
W=cancel(P0/2-z*(q*g*h-q*a*d/2)/d)
ok(H0-prime(H1)/2+H1**2/4-(p*p+W**2+prime(W)-Rational(1,4)))
c=(36-9*t*(a*a+2*a+5)+t*n*(12*a*a*t+9*a*(t+1)+15*t-45)+(1-t)*t*t*n*n*(4*a*a+8*a-10))/(18*d*d)
ok(W**2-prime(W)-Rational(1,4)-(1-t)*c/t)
print('PASS elimination of dY/a, Liouville weight and both potentials')
# Recover evolution by solving all three equations for temporal derivatives.
yt,bt,vt=symbols('yt bt vt')
system=Matrix([Yd+d*yt-v+a*Y+q*a*b,bd+vd+L*v-P+d*bt,
               t*(vd+L*v-Q+d*vt)+bd-w/q])
time=system.jacobian([yt,bt,vt])
ok(time.det()-t*d**3)
rhs=-time.inv()*system.subs({yt:0,bt:0,vt:0})
DY=q*t*(a*v+h*((H+q)*Y-X))-b-3*Y
DX=g*DY-I*(X-q*Y)+g*b+3*Y
def ddx(u):return D(u)+sum(diff(u,y)*z for y,z in zip((X,Y,b,v),(DX,DY,bd,vd)))
y1,b1,v1=[cancel(u.subs(Yd,DY)) for u in rhs]
def mass(y,b,v,dy):return (H+q)*y+(q*t*a*v-b-3*y-dy)/(q*t*h)
x1=cancel(mass(y1,b1,v1,ddx(y1)))
ok(x1-X+g*(DY+(1+q*a)*b+(5+a)*Y/2)/d)
ok(ddx(x1-q*y1)+I*(x1-q*y1)-g*b1-3*y1-ddx(y1))
ch,dc,r1,r2=symbols('ch dc r1 r2')
# Determine the two cutoff coefficients, keeping Y and X multiplied by chi.
mass_err=cancel(mass(ch*Y,ch*b+dc*r1,ch*v+dc*r2,ch*DY+dc*Y)-ch*X)
cons_err=dc*((X-q*Y)-g*r1-Y)
sol={r1:X/g-Y,r2:X/(g*q*t*a)}
for f in (mass_err,cons_err):ok(f.subs(sol))
assert cancel(mass_err.subs({**sol,r2:0}))!=0 and cancel(cons_err.subs({**sol,r1:0}))!=0
print('PASS time determinant, temporal mass, propagated constraint, cutoff with two omissions rejected')
u=symbols('u')
f=15*((3-u*u)*sin(u)-3*u*cos(u))/u**5
ok(diff(f,u,2)+6*diff(f,u)/u+f)
y=3*(sin(u)-u*cos(u))/u**3
ok(f+u*diff(f,u)/5-y)
assert series(y,u,0,6).removeO()==1-u**2/10+u**4/280
print('PASS explicit inner solution and nonsingular third derivative away from zero')
# Recheck the axial flux signs in real and imaginary components by polarization.
D0,D1,P1,P1d,f1,eps,xx,alpha,beta=symbols('D0 D1 P1 P1d f1 epsilon x alpha beta')
U,V,K,T=symbols('U V K T')
wgt=-P1d/P1-2*f1-eps/xx
flux=P1*(U*U+V*V)-D0*(K*K+T*T)
der=P1d*(U**2+V**2)-D1*(K**2+T**2)+wgt*flux
for u,v in [(U,K),(V,T)]:der+=2*P1*u*(v+f1*u)-2*v*((alpha-1-2*D1)*v+P1*u)
der+=2*beta*(K*T-T*K)
ok(der+eps*P1*(U**2+V**2)/xx-(2-2*alpha+3*D1-D0*wgt)*(K*K+T*T))
print('PASS polarized axial flux')
