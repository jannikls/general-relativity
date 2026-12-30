"""Linearize the orbit-frame Ricci tensor of the two-potential metric.
Units for first and second derivatives are W and W^2 respectively.
All identities are over rational functions, with no numerical specialization.
"""
from sympy import symbols, Rational, cancel, factor, diff, Matrix, expand
assert __debug__
x,a,n,s,Y,b,v=symbols('x a n s Y b v')
q=Rational(1,3);g=1+q;t=3*x*x;d=1-a;N=t*n
m=N-(3+a)/2;l=d+m-q*N; H=(1+q*a)/d
h=d*((3+a)/2-(t-1)*n)/g
Z=1+x*x*(2*h*H-a*a)
A=d*((1+q*a)*N-3*(a+1)/2)
F=-((4*a*(t-1)+36*t-20)*t*n*n+(18-66*t)*(1+a)*n+36*(1+a))/12
B=s*d
J=v-(B+a)*Y-q*a*b
w=b+3*Y+J
P=m*(w+(q-1)*b-2*Y)-B*b-2*(J+B*Y)
Q=n*(w+(1-q)*b+2*Y)-a*v+h*((H-q)*Y+q*(H-1)*b)
db=cancel((t*(Q-B*v-P)+w/q)/(1-t))
dv=cancel(P-(l+q*a*N)*v-db)
def D(f):
    return sum(diff(f,c)*u for c,u in zip((x,a,n,Y,b,v),(x*l,A,F/(t-1),J,db,dv)))
def check(v):
    u=cancel(v)
    assert u==0,str(factor(u))[:300]
def lin(f):return [cancel(diff(f,c)) for c in (Y,b,v)]
# Perturb the orthonormal derivatives and the four connections from
# lapse, radial length and area radius. Each tuple is (background, variation).
nu=q*N;mu=x*m;U=x*a;W=1
dn=(b+2*Y)*nu-q*db;dm=q*b*mu-x*(db+2*J+B*(b+2*Y))
dU=x*(v-a*Y);dW=w-Y
wr=q*a*N-1;wt=x*a*(nu-1)
def dot(f,df):
    z=x*D(f)+wt*f
    return z,x*(D(df)+B*df)+wt*df+q*b*z
def rad(f,df):
    z=D(f)+wr*f
    return z,D(df)+wr*df+(b+2*Y)*z
# Orbit Gaussian curvature and r^{-1} Hessian in the varied frame.
mt,dmt=dot(mu,dm);nr,dnr=rad(nu,dn)
K=mt-nr+mu**2-nu**2;dK=dmt-dnr+2*(mu*dm-nu*dn)
ut,dut=dot(U,dU);ur,dur=rad(U,dU);wr0,dwr=rad(W,dW)
L=ut+U**2-nu*W;dL=dut+2*U*dU-dn-nu*dW
R=wr0+W**2-mu*U;dR=dwr+2*dW-dm*U-mu*dU
T=ur+(U-mu)*W;dT=dur+(dU-dm)+(U-mu)*dW
# 2M/r^3 = r^{-2}+U^2-W^2. The trace of the radiation stress vanishes.
M=Z+U**2-1;dM=-2*Z*Y+2*U*dU-2*dW
rho=2*x*x*h;drho=g*b*rho
for z in [-K-2*L-rho,K-2*R-q*rho,T,M+L-R-q*rho]:check(z)
print('PASS background Ricci, all independent components',flush=True)
rows=[-dK-2*dL-drho,dK-2*dR-q*drho,-2*dT,dM+dL-dR-q*drho]
X=(H+q)*Y+(x*x*a*v-w)/(x*x*h)
spatial=D(X-q*Y)+(3-g*N)*(X-q*Y)-g*b-3*Y-J
temporal=D(X-q*Y)+(B+3*a-g*(m+2*a))*(X-q*Y)+q*(a*(g*b+3*Y)+J+B*Y)
# Residual of the spatial mass constraint in units of 8 pi rho.
S=cancel(spatial)
for name,u in zip(['00','11','01','22','temporal mass'],rows+[temporal]):
    r=cancel(u)
    ratio=cancel(diff(r,v)/diff(S,v))
    check(r-ratio*S)
    print('PASS',name,'constraint multiplier',factor(ratio),flush=True)
check(J+(1+q*a)*b+(5+a)*Y/2+(s-1)*d*X/g + S/g)
print('PASS mass elimination')
