"""Independent symbolic calculations using SymPy."""
import sympy as s
import platform
print("trace",s.__version__)
x,t,c,V,M,v,y,u,p,B,z=s.symbols('x t c V M v y u p B z',positive=True)
R=s.Rational
def verify(name,lhs,rhs=0):
    a=s.factor(s.together(lhs-rhs))
    if a!=0: raise ValueError((name,a))
    print("ok",name,s.factor(lhs))
dx=lambda q,k=1:s.diff(q,x,k)
dt=lambda q:s.diff(q,t)
L=lambda f,b: 2*dt(dx(f))+dx(x*x*dx(f))-2*b*x*dx(f)+(b*(b-1)-6)*f
U=lambda f,b: dt(f)+x*x*dx(f)/2-b*x*f
F=s.Function('F')(t,x)
for b in (0,1):
    verify('commute '+str(b),L(U(F,b),b+1)-U(L(F,b),b))
    verify('right inverse '+str(b),2*dx(U(F,b))-L(F,b),(3+b)*(2-b)*F)
    verify('left inverse '+str(b),2*U(dx(F),b)-L(F,b+1),(3+b)*(2-b)*F)
verify('lowering',dx(L(F,2),2)-L(dx(F,2),0))
verify('energy current',dt((x*x*dx(F)**2+6*F**2)/2)-dx(dt(F)*(dt(F)+x*x*dx(F)))+dt(F)*L(F,0))
for k in range(5):
    verify('homogeneous jet '+str(k),L(x**k,2),(k-4)*(k+1)*x**k)
verify('four derivatives', dx(L(F,2),4)-2*dt(dx(F,5))-x*x*dx(F,6)-6*x*dx(F,5))
# Alternative coordinates on a characteristic: x=2/(q-t), W=(q-t)^6 C(q).
q=s.symbols('q',positive=True)
xx=2/(q-t)
verify('characteristic',s.diff(xx,t),xx**2/2)
verify('transport multiplier',s.diff((q-t)**6,t)+3*xx*(q-t)**6)
verify('moment in q',xx**4*(1-t/q)**6*(-s.diff(xx,q)),32/q**6)
G=s.Function('G')
I=s.integrate(y**4/24,(u,t,2/y)) # integrated kernel
verify('shear mass',s.integrate(I,(y,0,2/t)),1/(15*t**4))
verify('mean radius',s.integrate(y*I,(y,0,2/t))*15*t**4,4/(3*t))
trace=s.integrate((s.integrate(I*(p-B*y)/2,(y,0,2/t)))**2/64,(t,4*B/p,s.oo))
verify('trace coefficient pi',trace*B**7/p**9,R(163,2140353331200))
d=p/(2*B)
bump=x**3*(d-x)**3
cs=s.integrate(bump,(x,0,d))**2/s.integrate(dx(bump,3)**2,(x,0,d))
energy=3*cs*(p/2)**2/(64*12**2)
verify('energy coefficient pi',energy*B**7/p**9,R(1,158544691200))
verify('gain',trace/energy,R(326,27))
# Unit-amplitude family, differentiated before evaluating on the horizon.
f=(t+c)**-3/(1+x*(t+c)/2)**3
P=U(U(f,0),1)/12
verify('raised profile',P,1/((t+c)**5*(1+x*(t+c)/2)))
verify('throat',L(P,2))
H=dx(P,5).subs(x,0)
verify('H',H,-R(15,4))
verify('secular jet',dx(P,6).subs(x,0),R(45,4)*(t+c))
verify('cap profile',dx(f,4).subs(t,0),R(45,2)*c/(1+x*c/2)**7)
E0=s.integrate(((x*dx(f))**2+6*f**2).subs(t,0)/2,(x,0,s.oo))
verify('family energy',E0,9/(7*c**7))
sig=-s.integrate(P.subs({x:0,t:u/(2*M**2)})/(16*M**4),(u,v,s.oo))
D=s.integrate(sig**2*M**2/2,(v,V,s.oo)) # V is physical lower cut in this line
verify('pi D',D,(2*M**2)**7/(7168*(V+2*M**2*c)**7))
verify('normalized',D/H**2*((V+2*M**2*c)/(2*M**2))**7,R(1,100800))
verify('slack',D.subs(V,0)*(45*c/2)**7/(-2*H)**9,R(243,44800))
# Polarizations, measure variation, stationary parameters and the redshift time.
a,b,h,k,w,e,j,l=s.symbols('a b h k w e j l',real=True)
T=s.Matrix([[a,b],[b,-a]])*l+s.Matrix([[h,k],[k,-h]])*l**2
sq=s.trace(T*T)*(1+l*w)/2
for i,r in [(2,a*a+b*b),(3,2*(h*a+k*b)+w*(a*a+b*b))]:
    verify('variation '+str(i),s.diff(sq,l,i).subs(l,0),s.factorial(i)*r)
verify('fourth shear',sq.subs({a:0,b:0}).expand().coeff(l,4),h*h+k*k)
mf=M+l*l*a+l**3*b
jf=M*M+l*l*j+l**3*e
eta=mf**2-(jf/mf)**2
verify('discriminant',s.series(eta,l,0,4).removeO(),4*M*(a*l*l+b*l**3)-2*(j*l*l+e*l**3))
verify('scaled inverse limit',s.limit(t*(2*(M+a*t*t)**2/s.sqrt(4*M*t*t*(p+t*h))+2*(M+a*t*t)),t,0,dir='+'),M**R(3,2)/s.sqrt(p))
chi=1-(1-2*t**2)**2
verify('finite correction squared',s.cancel(4/chi-1/t**2),1/(1-t*t))
print('clock at 1/10',s.N(2+2/s.sqrt(chi.subs(t,R(1,10))),25))
r=M+x
verify('area slope / 2pi',s.integrate(dx(s.sqrt((r*r+M*M)**2-M*M*x*x*(1-z*z))).subs(x,0),(z,-1,1)),4*M)
# Check compact differential operator against test monomials (span up to order 2)
for i in range(3):
    for n in range(3):
        F=(1+x)**(-n-1)*(t-2*x-4*s.log(1+x))**i
        op=2*((1+x)**2+1)*dt(dx(F))-6*(1+x)*dt(F)+x*x*dx(F,2)-2*x*dx(F)
        raw=op.subs(t,u+2*x+4*s.log(1+x)).subs(x,1/y-1)/y
        P=y**n*u**i
        compact=(16*y*y-24*y-16)*s.diff(P,u,2)+(2-14*y*y+8*y**3)*s.diff(P,u,y)+(8-30*y+12*y*y)*s.diff(P,u)+y*y*(1-y)**2*s.diff(P,y,2)+(6*y-10*y*y+4*y**3)*s.diff(P,y)+(4-6*y+2*y*y)*P
        verify('pullback '+str((i,n)),raw-compact)
# Orthogonal projection by associated Legendre integrals
Y=lambda n:s.assoc_legendre(n,2,z)*s.sqrt(R(2*n+1,2)*s.factorial(n-2)/s.factorial(n+2))
alpha=lambda n:s.sqrt(R((n+1)**2-4,(2*n+1)*(2*n+3)))
for i in range(2,6):
    for j in range(i,6):
        prod=Y(i)*Y(j)*s.I**(j-i)
        verify('Z '+str((i,j)),s.integrate(-4*s.I*z*prod,(z,-1,1)),4*alpha(i) if j==i+1 else 0)
        verify('S '+str((i,j)),s.integrate((1-z*z)*prod,(z,-1,1)),{0:1-alpha(i)**2-alpha(i-1)**2,2:alpha(i)*alpha(i+1)}.get(j-i,0))
# Initial charge via complex residue, including the tilt of the initial slice.
r=1+x
F=(3*r-2)/r**8
J=2*(r*r+1)*dx(F)-6*r*F
W=(2+4/r)*(x*x*dx(F)+x*F)
for name,val,expected in [('J',J,3660),('tilt',W,-476),('H',6*(J-W),24816)]:
    verify('residue '+name,s.residue(val/x**5,x,0),expected)
f0=y**6*(3-2*y)
verify('static primitive 2',(-4*s.diff(f0,y)-10*f0).subs(y,1)/(-4),R(13,2))
verify('static primitive 3',-4*alpha(2)*f0.subs(y,1)/(-10),2*s.sqrt(7)/35)
print('INDEPENDENT SYMBOLIC PASS')
