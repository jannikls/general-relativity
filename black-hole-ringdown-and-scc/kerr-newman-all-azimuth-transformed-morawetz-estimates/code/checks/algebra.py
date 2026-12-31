"""Exact checks for the two gauges, currents and parameter ranges."""
import sympy as s
def check(label, *residuals):
    for r in residuals:
        if s.factor(r)!=0: raise ValueError((label,s.factor(r)))
    print('PASS',label,len(residuals))
x,D,k,L,B,y,W,m,a,H,N,q,ell,d=s.symbols('x D k L B y W m a H N q ell d',positive=True)
dot=lambda f:x*s.diff(f,x)
R=k*x**2+2*(1+D)*x+4
rho=dot(R)/R
z=x/(x+2)
u=s.Function('u')(x)
v=R**s.Rational(-1,4)*u
ss=lambda f:dot(f)/s.sqrt(R)
P=s.Function('P')(x)
check('change of gauge', (dot(dot(v))+P*v)-R**s.Rational(3,4)*(ss(ss(u))+(P-dot(rho)/4+rho**2/16)*u/R))
f=s.Function('f')(x)
g=s.Function('g')(x)
def current(f,g,p):return f*(dot(u)**2+p*u**2)+g*u*dot(u)-dot(g)*u**2/2
def bulk(f,g,p):return dot(dot(u))+p*u, dot(f)+g, f*dot(p)+(dot(f)-g)*p-dot(dot(g))/2
h,K,I=bulk(f,g,P)
check('forced current',dot(current(f,g,P))-h*(2*f*dot(u)+g*u)-K*dot(u)**2-I*u**2)
r=dot(P)/(4*P)
b=dot(u)+r*u
check('WKB corrected energy',dot(b*b/s.sqrt(P)+s.sqrt(P)*u*u)-2*b*(h+(dot(r)-r*r)*u)/s.sqrt(P))
e=s.Function('e')(x)
p=k*x*x+B*x+4-L*z
F=(1-y/x)/s.sqrt(x)
G=(1+3*y/x)/(2*s.sqrt(x))
_,K,I=bulk(F,G,W*W*p+e)
check('convex barrier',K-3*y*x**s.Rational(-3,2),s.sqrt(x)*I-W*W*((k+2*L/((x+2)**2*(y+2)))*(x-y)**2-p.subs(x,y))-(1-y/x)*dot(e)+e+(1+27*y/x)/16)
C=s.symbols('C')
for alpha in [0,s.Rational(1,2)]:
    f=x**(-alpha)
    _,K,I=bulk(f,f,k*x*x+B*x+C+e)
    check('plateau '+str(alpha),K-(1-alpha)*f,I/f-((1-alpha)*k*x*x-alpha*B*x-(1+alpha)*(C+e)+dot(e)-alpha**2/2))
check('join gains',current(x**(-s.Rational(1,2)),x**(-s.Rational(1,2)),P).subs(x,1)-current(1,1,P).subs(x,1)-u.subs(x,1)**2/4)
phi=R/z-2*a*m*(x+2)/W
b=1+D+k-a*m/W
check('optical root and critical level',dot(phi)*x/2-(k*x**3+b*x**2-4),
    (phi-phi.subs(x,y)-(x-y)**2*(k+8/(x*y**2))).subs(m,W*(1+D+k-4/y**2+k*y)/a))
h=1+D+2*s.sqrt(k)
t=(W+2*m*a/(2*h))/(W+2*m*a*x/R)
check('matching Coulomb jet', (t-1).subs(x,2/s.sqrt(k)),dot(t).subs(x,2/s.sqrt(k)),dot(t*(W+2*m*a*x/R)))
A=s.symbols('A')
kk=(ell-1)*(ell+2)
check('static block', (ell+2)*(kk-ell**2+4)-(ell+2)**2,(ell+2)*(kk-ell**2+d**2)-d**2*kk-(ell**2-4)*(1-d**2))
Q=3*d/(4-d*d)
t=(1+Q*Q)/(1-Q*Q)
b=2*Q/(1-Q*Q)
check('angular linear terms',t*t-b*b-1,d*b-t-(7*d*d-16)/(16-d*d),d*t-b+d*(8+d*d)/(16-d*d))
print('PASS symbolic verification',s.__version__)
