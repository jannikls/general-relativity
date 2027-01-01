"""Exact algebra over Q with formal parameters, on series-c."""
import sympy as s
from math import factorial as fac
def require(ok, detail="exact verification failed"):
    if not ok: raise ValueError(detail)
print('verification',s.__version__)
I=s.I
Q=s.Rational
def check(label,t):
    e=s.expand(s.fraction(s.together(t))[0])
    require(e==0,(label,e))
    print("ZERO",label)
def reject(label,t):
    require(s.expand(s.fraction(s.together(t))[0])!=0)
    print("NONZERO",label)
# Static positive-spin Teukolsky equation, dimensionless z and alpha=am/d.
z,h,l,alpha=s.symbols('z h l alpha')
d=z*(z+1)
f=(-h*d.diff(z)+I*alpha)/d
check('hypergeometric first derivative',2*d*f+(h+1)*d.diff(z)-((1-h)*(2*z+1)+2*I*alpha))
check('hypergeometric potential',d*(f.diff(z)+f*f)+(h+1)*d.diff(z)*f+(alpha**2+I*h*alpha*d.diff(z))/d-(l-h)*(l+h+1)+(l+h)*(l-h+1))
for H in (1,2):
    for L in range(H,9):
        n=L+H
        # triangular recurrence with leading coefficient fixed to one
        u=s.Integer(1)
        for j in range(n,0,-1):
            u*=j*(j-H+2*I*alpha)/((L+H)*(L-H+1)-(j-1)*(j-2*H))
        product=s.prod(j+2*I*alpha for j in range(1-H,L+1))*Q(fac(L-H),fac(2*L))
        check('ingoing constant h=%d l=%d'%(H,L),u-product)
    C=4*Q(fac(2*H),fac(2*H)*s.factorial2(2*H+1))**2
    print('signed greybody coefficient h',H,C)
    require(C==[0,Q(4,9),Q(4,225)][H])
M,a,m,k,B,b,t,c=s.symbols('M a m k B b t c',nonzero=True)
for H in (1,2):
    # B=2Mr+, b=Ms, t=|am|. Remove only the thermal coth.
    tr=s.prod(4*((j*b)**2+t**2) for j in range(1-H,H+1))/((2*B)**(2*H)*fac(2*H)**2)
    if H==1:
        power=B/(2*s.pi)*(4*s.pi/3)*tr
        ans=t*(b*b+t*t)/3
    else:
        power=B/(4*s.pi)*(16*s.pi/5)*tr/((b/B)**2+(t/B)**2)
        ans=Q(2,45)*t*(b*b+t*t)*(b*b+t*t/4)
    check('absolute transfer h=%d'%H,power/(2*t/B)-ans)
    reject('omit overlap half h=%d'%H,power/(t/B)-ans)
    for j in range(H+1):
        p=s.expand(s.prod((1-c*c)+(j*c/i)**2 for i in range(1,H+1)))
        print('h,m',H,j,'poly',s.factor(p),'endpoint divided by pi',j*p.subs(c,1))
        if H==2:
            check('GLR m=%d'%j,p-(1+(j**2-1)*c*c)*(1+Q(j*j-4,4)*c*c))
# Stationary Maxwell projection. Use flux variables to keep the residual small.
r,x,L,J,R,F,S,G,Y,U,Z,V=s.symbols('r x L J R F S G Y U Z V')
D=r*r-2*M*r+a*a
q=1-x*x
k=I*a
H=D+k*k*q
w=r+k*x
sig=r*r+a*a*x*x
f=H/sig
eps=1-2*M/w
tw=2*M*a*x/sig
def dr(P):
    return s.diff(P,r)+F/D*s.diff(P,R)+(L-a*a*m*m/D)*R*s.diff(P,F)+G/D*s.diff(P,S)+(J-a*a*m*m/D)*S*s.diff(P,G)
def dx(P):
    return s.diff(P,x)+U/q*s.diff(P,Y)+(m*m/q-L)*Y*s.diff(P,U)+V/q*s.diff(P,Z)+(m*m/q-J)*Z*s.diff(P,V)
def residual(p):
    return f*(dr(D*dr(p))+dx(q*dx(p))-m*m*(1/q-a*a/D)*p) -D*eps.diff(r)*dr(p)-q*eps.diff(x)*dx(p)
N=F*Y-k*R*U
P=G*Z+k*S*V
check('Ernst identity for arbitrary M,a,L,m',residual(N/w))
reject('wrong angular sign',residual((F*Y+k*R*U)/w))
check('twist divergence',dr(D*dr(tw)/f**2)+dx(q*dx(tw)/f**2))
# Conjugate chirality, same exp(im phi), multiplied by sin(theta)
psi=(F*Y+k*R*U)/(r-k*x)
check('Kinnersley phi0 factorization',(-q*dx(psi)-m*psi-k*q*(dr(psi)+k*m/D*psi))-w*f*(F+k*m*R)/D*(-U-m*Y))
direct=D/f*(P/(r-k*x)*dr(N/w)-N/w*dr(P/(r-k*x)))-I*D*dr(tw)/f**2*N*P/sig
reduced=D/H*(P*dr(N)-N*dr(P)+2*k*x/H*N*P)
check('bilinear reduction',direct-reduced)
surface=-k*q/H*F*G*Y*Z+k*R*S*(m*m*Y*Z-D/H*U*V)+D/H*(F*S*V*Y-R*G*U*Z)
check('exact angular divergence',reduced-(R*G-F*S)*(m*m*Y*Z+U*V)/q-dx(surface))
reject('omit twist current',direct+I*D*dr(tw)/f**2*N*P/sig-reduced)
# Independent Hessian by Cartesian derivatives (no tensor formula used).
X=s.Matrix(s.symbols('X:3'))
e=s.Matrix(s.symbols('e:3'))
n=s.Matrix(s.symbols('n:3'))
rad2=X.dot(X)
Phi=s.Rational(1,2)*sum(e[i]*e[j]*s.diff(rad2**(-Q(1,2)),X[i],X[j]) for i in range(3) for j in range(3))
T=s.hessian(Phi,list(X))
axes=[s.eye(3)[:,i] for i in range(3)]
def decomp(T):
    a,d,u=T[0,:]
    b,v=T[1,1],T[1,2]
    return s.Matrix([Q(3,2)*T[2,2]**2,2*(u*u+v*v),(a-b)**2/2+2*d*d])
def subs(A,B):return dict(zip(list(A),list(B)))
u=n.dot(e)
for i in range(3):
    for j in range(i,3):
        model=(105*u*u-15)*n[i]*n[j]+(3-15*u*u)*int(i==j)-30*u*(n[i]*e[j]+n[j]*e[i])+6*e[i]*e[j]
        actual=s.cancel(2*T[i,j]*rad2**Q(9,2)).subs(subs(X,n))
        # eliminate n.n-1 and e.e-1 over Q
        rem=s.reduced(s.expand(actual-model),[n.dot(n)-1,e.dot(e)-1],*list(n),*list(e))[1]
        check('STF Hessian %d%d'%(i,j),rem)
for i,j,expected in [(2,2,0),(2,0,Q(8,13)),(0,0,6),(0,1,Q(98,13)),(0,2,Q(50,13))]:
    t=T.subs(subs(X,axes[i])).subs(subs(e,axes[j]))
    weights=decomp(t)
    norm=s.trace(t*t)
    require(sum(weights)==norm and t.trace()==0)
    values=weights/norm
    result=values[1]/4+8*values[2]
    require(result==expected)
    print('lab',i,j,'diagonal',list(t.diagonal()),'norm',norm,'weights',list(values),'limit/pi',result)
A,B,D0,U,V=s.symbols('A B D0 U V')
T=s.Matrix([[A,D0,U],[D0,B,V],[U,V,-A-B]])
w0,w1,w2=decomp(T)
check('STF sum',s.trace(T*T)-w0-w1-w2)
check('Poisson torque identity',8*(1+3*c*c)*s.trace(T*T)-3*(4+17*c*c)*(T**2)[2,2]+15*c*c*T[2,2]**2-2*(1-3*c*c/4)*w1-8*(1+3*c*c)*w2)
# Far-zone EM leakage from angular and radial derivatives before taking norms.
v,y,eps=s.symbols('v y eps',real=True) # v=sin(theta), y=1/r
def theta(expr):
    return x*s.diff(expr,v)-v*s.diff(expr,x)
def up(l,Y):
    R=y**(l+1)*(1+(l+1)*y)
    return s.series(-((1/y**2-2/y+c**2)*(-y*y*s.diff(R,y))*Y+I*c*v*R*theta(Y))*y/((l+1)*(1+I*c*x*y)),y,0,l+3).removeO()
def grad(p):
    return s.expand((x/2+y*eps)*(1-y)*(-y*y*s.diff(p,y))+v*y*theta(p))
p=up(1,v)
print('dipole normalized',p)
check('leading null',grad(p).coeff(y,3))
check('real tilt and imaginary dipole',grad(p).coeff(y,4).subs(v**3,v*(1-x**2))-v*(x/2-2*eps+I*c*Q(3,2)*(1-x*x/2)))
check('quadrupole one',grad(up(2,v*x)).coeff(y,4).subs(v**3,v*(1-x**2))+v*(1-x*x/2))
check('quadrupole two',grad(up(2,v*v)).coeff(y,4)-v*v*x/2)
def coupling(l,m):
    return Q(2*l*(l+1),(2*l+1)**2)*Q(fac(l-1),fac(2*l))**2*s.prod(4*(j*j*(1-c*c)+(m*c)**2) for j in range(1,l+1))
def ang(l,m):
    return Q((2*l+1)*fac(l-m),4*fac(l+m))*s.legendre(l,x).diff(x,m)**2
r1=s.cancel((coupling(2,1)*ang(2,1)/x**2)/(coupling(1,1)*ang(1,1)))
r2=s.cancel(coupling(2,2)*ang(2,2)/(coupling(1,1)*ang(1,1)))
print('m=1,2 quadrupole ratios before thermal',r1,r2)
check('equatorial',r1+9*c**2/4-Q(3,5)*(1+3*c**2))
coef=s.expand(((r1+9*c**2/4)*(1-x**2)*(1-x**2/2)**2+2*r2*((1-x**2)*x/2)**2).subs(c,1))
check('latitude formula',coef-(1-x*x)*(24-21*x*x+3*x**4)/10)
print('latitude 3/5 divided by pi',coef.subs(x,Q(3,5)),s.N(coef.subs(x,Q(3,5)),12))
reject('constant universal floor',coef.subs(x,Q(3,5))-Q(12,5))
print('PASS exact algebra')
