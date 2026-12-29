"""Exact algebra checks for the period and root identities. No imported orbit routines or floating point."""
import sympy as s
if not __debug__:
    raise RuntimeError("Run without -O")

def zero(f):
    assert s.cancel(f)==0, s.factor(f)
def passed(title):
    print("verified:",title,flush=True)

r,w,E,L,a,Q,A,g,b,Y=s.symbols('r w E L a Q A g b Y')
J=L**2+a**2*(1-E**2)+Q
C=(L-a*E)**2+Q
Delta=r**2-2*r+a**2
R=-(1-E**2)*r**4+2*r**3-J*r**2+2*C*r-a**2*Q
zero(R-(E*(r**2+a**2)-a*L)**2+Delta*(r**2+C))
zero(R.diff(Q)+Delta)
dr=s.Symbol('dr')
zero(R.diff(Q,2)+2*R.diff(Q,r)*dr+R.diff(r,2)*dr**2-
     (R.diff(r,2)*dr**2-4*(r-1)*dr))
# directional derivatives used by the verifier
da,de,dl=s.symbols('da de dl')
dx=lambda f:sum(f.diff(x)*v for x,v in [(a,da),(E,de),(L,dl)])
zero(dx(R)-(-dx(1-E**2)*r**4-dx(J)*r**2+2*dx(C)*r-2*a*da*Q))
p=g+b
X=1-w*p/2
j=Y+2*X*p+w*g*b
c=Y*p/2+X*g*b
D=j-3*X*p
S=X**2-w*Y
M=X-w*g
zero(-(w*r**2-2*X*r+Y)*(r-g)*(r-b)-(-w*r**4+2*r**3-j*r**2+2*c*r-Y*g*b))
zero(S-M*(X-w*b)+w*D)
zero(M**2-S-w*(D-M*(g-b)))
Kg=Y-2*X*g+w*g**2
Kb=Y-2*X*b+w*b**2
zero(D**2-S*(g-b)**2-Kg*Kb)
zero(Kb-Kg-2*(1-w*p)*(g-b))
zero(j-Kb-2*X*(g+2*b)-w*b*(g-b))
zero(c-j-(Y*(p-2)/2+(X-w)*g*b-2*X*p))
zero((1-w*p)+w*b/2-X+w*g/2)
zero(Delta.subs(r,b)-Delta.subs(r,g)-(g-b)*(2-p))
zero(p*(g-b)-(2-p)*(2*g+b)-(g*(3*g-4)+(3*g-2)*b))
zero(D**2+3*S*(g-b)**2-(j**2-12*c+12*w*Y*g*b))
zero(D**3-9*D*S*(g-b)**2-(j**3-18*j*c-36*j*w*Y*g*b+54*w*c**2+54*Y*g*b))
# Cross-ratio substitution in the radial integral.
u,m,n,o,x=s.symbols('u m n o x')
z=(u-n)*(r-m)/((u-m)*(r-n))
mu=(u-m)*(n-o)/((u-n)*(m-o))
zero(z.diff(r)**2*(u-r)*(r-m)*(r-n)*(r-o)-(u-n)*(m-o)*z*(1-z)*(1-mu*z))
for root,sgn in [(u,1),(m,-1),(n,1),(o,-1)]:
    want={u:(m-n)/((u-m)*(u-n)),m:-1/(u-m)-1/(m-o),
          n:1/(n-o)+1/(u-n),o:-(m-n)/((n-o)*(m-o))}[root]
    zero(mu.diff(root)/mu-want)
zero(1-mu-(u-o)*(m-n)/((u-n)*(m-o)))
zero((w*(u-n)*(m-o)+w*(u-o)*(m-n))/2-
     (w*u*m-w*(u+m)*(n+o)/2+w*n*o))
zero(w*(u-n)*(m-o)-w*(u-o)*(m-n)-w*(u-m)*(n-o))
passed('Kerr, Vieta, cross ratio, root motion and monotonicity identities')

i=s.symbols('i',integer=True,nonnegative=True)
ratio=(4*i+1)*(4*i+3)/(16*(i+1)**2)
zero(ratio-((4*i+1)*(4*i+3)/4)/((2*i+1)*(2*i+2))*(2*i+1)/(2*i+2))
zero((i+1)*ratio-i-s.Rational(3,16)/(i+1))
zero(ratio*(i+1)**2-i*(i+1)-s.Rational(3,16))
j=x+Q
t=4*A*Q/j**2
zero(t.diff(Q)-4*A*(j-2*Q)/j**3)
zero(j**2-4*A*Q-((Q-A)**2+(x-A)*(2*Q+x+A)))
h0=s.Rational(3,16)
h1=2*h0*ratio.subs(i,1)-h0**2
zero(h1-s.Rational(87,512))
zero((s.Rational(1,2)/j**2+h1*t.diff(Q)**2+h0*t.diff(Q,2)).subs(Q,0)-
     (1/(2*x**2)-3*A/x**3+87*A**2/(32*x**4)))
# Spherical residue vs scaled symmetric expression, at r1=r2=u.
# P=w(r-g)(r-b); R=-(r-u)^2 P; S'=-w^2 Delta/P.
P=w*(r-g)*(r-b)
d=P.subs(r,u)
dg=-Delta.subs(r,g)/(w*(u-g)**2*(g-b))
db=Delta.subs(r,b)/(w*(u-b)**2*(g-b))
Dp=1-3*(1-w*(g+b))*(dg+db)
Sp=-w**2*Delta.subs(r,u)/d
logr=-Dp/(2*d)+h0*Sp*(g-b)**2/d**2
res=-((Delta.diff(r,2)/P-3*Delta.diff(r)*P.diff(r)/P**2-
       3*Delta*P.diff(r,2)/(2*P**2)+15*Delta*P.diff(r)**2/(4*P**3))/4).subs(r,u)
# replace w by 2/(2u+g+b)
zero((logr-res).subs(w,2/(2*u+g+b)))
# section 8 circular specialization, reducing b=r3 and r4=0
h,T=s.symbols('h T')
rho=1+2*T+h*T**2
pol=(13*h**4+3*h**3-49*h**2-51*h+180)*T**2-2*(h-3)*(5*h**3+5*h**2+3*h-45)*T+(h-3)**2*(h**2+15)
jc=(h+3)*rho/h
Ac=(h-1)*(1-T)**2/h
circ=3*h*pol/(4*(h-3)**3*(h+3)**2*rho**2)
zero(s.together(-1/(2*jc)+3*Ac/(4*jc**2)-res.subs({b:0,g:2*rho/(h-1),u:rho,w:(h-1)/(h*rho),a**2:(1-T)**2*rho})-circ))
zero(circ.subs(h,5)-75*(3*T-1)*(15*T-1)/(64*(1+2*T+5*T**2)**2))
zero(((1-T)**2*rho).subs({T:s.Rational(1,3),h:5})-s.Rational(80,81))
passed('Gauss series, polar and equatorial jets, inclined spherical formula and circular threshold')

d,v,dd,v1,d2,v2=s.symbols('d v dd v1 d2 v2')
f=lambda y:y.diff(d)*dd+y.diff(dd)*d2+y.diff(v)*v1+y.diff(v1)*v2
I=d**2*(1+3*v)
H=d**3*(1-9*v)
K=s.factor(2*I*f(H)-3*H*f(I))
disc=s.factor(I**3-H**2)
zero(K-27*d**5*v1*(v-1))
zero(disc-27*d**6*v*(1-v)**2)
pp=s.factor(f(disc)/disc-f(K)/K)
zero(pp-dd/d-(1-2*v)*v1/(v*(1-v))+v2/v1)
c0=dd/(2*d)
e=f(I)/(4*I)
zero(f(c0-e)+pp*(c0-e)-c0**2+e**2-3*v1**2/(16*v*(1-v))+5*K**2/(144*I**2*disc))
# polynomial cancellation for q_r
I,H,u,v,l,m=s.symbols('I H u v l m')
K=2*I*v-3*H*u
disc=I**3-H**2
Nr=(36*l*I-45*u*u)*disc*K+36*u*I*((3*I*I*u-2*H*v)*K-disc*(2*I*m-u*v-3*H*l))-5*K**3
assert s.rem(Nr,I**2,I)==0
der=lambda y:y.diff(Q)
den=Q*(x-Q)*(j**2-4*A*Q)
pt=(4*A*Q**2-8*A*Q*x-2*Q**3+Q**2*x+4*Q*x**2+x**3)/den
qt=(-A*Q-3*A*x-Q**2+3*Q*x+2*x**2)/(4*den)
zero(pt-1/j-der(t)/t+der(t)/(1-t)+der(der(t))/der(t))
zero(qt+3/(4*j**2)-pt/(2*j)+3*der(t)**2/(16*t*(1-t)))
passed('rational Picard-Fuchs equations and denominator cancellation')

# Degree accounting with general monic I,H, plus genericity witness on the
# independent coefficient space (no assumption that the example is an orbit).
i1,i0,k2,k1,k0=s.symbols('i1 i0 k2 k1 k0')
I=Q**2+i1*Q+i0
H=Q**3+k2*Q**2+k1*Q+k0
K=s.Poly(2*I*der(H)-3*H*der(I),Q)
disc=s.Poly(I**3-H**2,Q)
assert K.degree()==3 and disc.degree()==5
zero(K.LC()-disc.LC())
zero(disc.LC().subs({i1:2*x-12+12*A,k2:3*x-18-36*A+54*w})-108*(A-w))
witness={i1:3,i0:5,k2:7,k1:11,k0:1,x:4,A:2}
simple=(K.as_expr()*(x-Q)).subs(witness)
other=(disc.as_expr()*I*Q*(j**2-4*A*Q)).subs(witness)
assert s.gcd(simple,der(simple))==1 and s.gcd(simple,other)==1
# leading terms of normalized coefficients and comparison numerators
z0,z1=s.symbols('z0 z1')
def gen(n,lead):
    return lead*Q**n+sum(s.Dummy()*Q**i for i in range(n))
dr,dt=gen(8,z0),gen(4,z1)
pr,pt=gen(7,2*z0),gen(3,2*z1)
qr,qt=gen(6,z0/4),gen(2,z1/4)
assert [s.degree(y,Q) for y in [pr*dt-pt*dr,qr*dt-qt*dr,pt*qr-qt*pr]]==[10,9,8]
dr,dt,pr,pt,qr,qt=s.symbols('dr dt pr pt qr qt')
B=pr*dt-pt*dr
C=qr*dt-qt*dr
zero((pt*C-qt*B)/dt-(pt*qr-qt*pr))
# Check the two Riccati subtractions and apparent-pole argument.
Y,Z,y,z,P,U,V,W=s.symbols('Y Z y z P U V W')
zero(P*(Y*z-Z*y)+Y*(-U*z-V*Z)-Z*(-P*y-W*Y)-Y*((P-U)*z+(W-V)*Z))
zero((-Y**2-U*Y-V)-(-Z**2-U*Z-V)+(Y+Z+U)*(Y-Z))
cc,cp=s.symbols('cc cp')
Rp=-cp-(V-cp+cc**2-U*cc)
zero(-Rp-cc**2+U*cc-V)
passed('Wronskian, Riccati, degree and apparent-pole tests')

# Near-horizon and escape expansions, checking polynomial coefficients
eps,ell,X0,qq=s.symbols('eps ell X0 qq')
kappa=3*E**2-1-Q
B0=1+E**2+Q
zero(R.subs({a:1,L:2*E})-(r-1)**2*(-(1-E**2)*r**2+2*E**2*r-Q))
def horizon(power,shift):
    spin=1-eps**power/2
    return R.subs({r:1+eps*X0,a:spin,L:2*E+eps**shift*ell})
N=kappa*X0**2-4*E*ell*X0+ell**2+B0
zero(s.series(horizon(2,1),eps,0,3).removeO()-eps**2*N)
zero(s.discriminant(N,X0)-4*B0*(ell**2-kappa))
P3=2*(2*E**2-1)*X0**3-qq*X0**2-4*E*ell*X0+4*E**2
zero(s.series(horizon(3,2).subs(Q,3*E**2-1+eps*qq),eps,0,4).removeO()-eps**3*P3)
zero(R.subs(E,1)-(2*r**3-(L**2+Q)*r**2+2*((L-a)**2+Q)*r-a**2*Q))
zero((D-M*(g-b)).subs(w,0)/2+g-Y/2)
eta=s.Symbol('eta')
P4=-X0**4/2+2*eta*X0**3-qq*X0**2-4*s.sqrt(s.Rational(1,2))*ell*X0+2
# E(eps) on this scale; the replacement E^2=(1+eta*eps)/2 is exact
quartic=s.expand(horizon(4,3).subs(Q,3*E**2-1+eps**2*qq))
quartic=quartic.subs(E,s.sqrt((1+eta*eps)/2))
zero(s.series(quartic,eps,0,5).removeO()-P4*eps**4)
for k in (3,4):
    v=s.Symbol('v')
    scale=eps**(k-2)
    zero(s.diff((Q-3*E**2+1)/scale,Q)-1/scale)
passed('escape, near-NHEK, cubic and quartic transition polynomials')
# Differentiated Vieta formulas and radial log jets as used at the equator.
f1,f2=s.Function('g')(Q),s.Function('b')(Q)
sumr=f1+f2
xx=1-w*sumr/2
dd=x+Q-3*xx*sumr
mg,mb=xx-w*f1,xx-w*f2
ss=mg*mb-w*dd
kk=(f1-f2)/dd
zero(der(dd)-1+3*(1-w*sumr)*der(sumr))
zero(der(der(dd))-3*w*der(sumr)**2+3*(1-w*sumr)*der(der(sumr)))
zero(der(der(ss))-der(der(mg))*mb-2*der(mg)*der(mb)-mg*der(der(mb))+w*der(der(dd)))
zero(s.together(der(der(kk))*dd-der(der(f1-f2))+der(der(dd))*kk+2*der(dd)*der(kk)))
s1,k1,d1=s.Function('S')(Q),s.Function('k')(Q),s.Function('D')(Q)
v=s1*k1**2
zero(der(der(v))-der(der(s1))*k1**2-4*der(s1)*k1*der(k1)-2*s1*(der(k1)**2+k1*der(der(k1))))
hh=s.Function('h')
zero(der(der(d1)/(2*d1)-der(v)*hh(v))-der(der(d1))/(2*d1)+der(d1)**2/(2*d1**2)+der(der(v))*hh(v)+der(v)*der(hh(v)))
# Scale, Landen transform, and escape estimates.
px,qx,y=s.symbols('p q y')
zz=qx*y-px/y
zero((zz**2+4*px*qx)*(zz**2+(px+qx)**2)-zz.diff(y)**2*(1+y**2)*(px**2+qx**2*y**2))
zero((x**2-4*A*Q)-(x+2*s.sqrt(A*Q))*(x-2*s.sqrt(A*Q)))
zero(der(dd)/(2*dd)-1/(2*(x+Q))-3*(xx*sumr-(x+Q)*der(xx*sumr))/(2*(x+Q)*dd))
zero(s.together((Delta.subs(r,b)/Kb-Delta.subs(r,g)/Kg)/(g-b)-(2-p)/Kb+2*(1-w*p)*Delta.subs(r,g)/(Kb*Kg)))
# Cusp identities on the constrained solution, including the control determinant.
nu=s.Function('nu')(E,L,Q)
F=nu.diff(Q)/nu
at={nu.diff(Q):0,nu.diff(Q,2):0}
zero((nu*F.diff(Q,2)-nu.diff(Q,3)).xreplace(at))
control=nu.diff(E)*nu.diff(Q,L)-nu.diff(L)*nu.diff(Q,E)
zero((nu*(nu.diff(E)*F.diff(L)-nu.diff(L)*F.diff(E))-control).xreplace(at))
zero(-(nu.diff(Q,E)-nu.diff(Q,L)*nu.diff(E)/nu.diff(L))/nu.diff(L)-control/nu.diff(L)**2)
# Taylor model identities and the two direction-polarization rules.
zero(1/y-sum((1-y/x)**i/x for i in range(9))-(1-y/x)**9/y)
t2,t3,t4,t5=s.symbols('t2 t3 t4 t5')
pol2=t2+t3*y+t4*y**2
pol3=pol2+t5*y**3
zero((pol2.subs(y,1)-pol2.subs(y,-1))/2-t3)
zero(pol3.subs(y,1)+pol3.subs(y,-1)-2*pol3.subs(y,0)-2*t4)
passed('equatorial chain rules, Landen transform, escape, cusp and series identities')
print('ALL EXACT CHECKS PASSED')
