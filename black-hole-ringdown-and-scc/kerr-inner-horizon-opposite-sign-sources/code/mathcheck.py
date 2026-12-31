"""Independent algebra and certificates for scalar margins. Run on a numerical host."""
from flint import arb as A,ctx
import sympy as sp
ctx.prec=158
pi=A.pi()
def identity(label,f):
    assert sp.cancel(f)==0,(label,sp.cancel(f))
    print("EXACT",label)
x,y,r,B,K,p,T,m,a,w,z,d,Q,t=sp.symbols('x y r B K p T m a w z d Q t',nonzero=True)
I=sp.I
# x=e^X, y=e^Y. Use the two signed current equations to solve the continued power.
for k,s in [(1,1),(1,-1),(-1,-1)]:
    A0=B+k*s
    G=1-r
    chi=k/(x-1/x)
    n=chi*x**(-k)
    u=1/(y**(2*s)-1)
    first=s*k*chi*(1/x-r*x)
    second=s*k*chi*G*y/x
    Vin=(second-y*first)/(y-1/y)
    identity('power '+str((k,s)),Vin-r*(u+(1+s)//2))
    interference=Vin-((n+(1-k)//2)*B+r*(n+(1+k)//2)*A0)
    ev=((1+2*n)*(B+r*A0)+k*G*A0+2*interference-1-2*u)/2
    identity('density '+str((k,s)),ev-G*(k*B-s/(y**2-1)))
    trace=x/y+y/x-k*s*B*(x-1/x)*(y-1/y)
    identity('trace '+str((k,s)),ev-s*G*(y/x+1/(x*y)-trace)/((x-1/x)*(y-1/y)))
h,b,g=sp.symbols('h b g',nonzero=True)
Z=1/(x*x*r)
M=(x*x-1)*r/G-1
identity('positive crossing',G*Z/(1-Z)-1/M)
identity('superradiance',-G/(1-r*x*x)-1/M)
# Radial reduction and determinant. The two middle-point prefactors have opposite log slopes.
H=2*(1-d)*w-a*m
K=2*(1+d)*w-a*m
D=2*d
E=sp.symbols('E')
r0=1+d+z
Delta=z*(z+D)
Kr=(r0**2+1-d*d)*w-a*m
L=2*I*d*w
alpha=6-4*I*(1+d)*w
beta=-2*w*K-3*L
gamma=6-Q-10*I*(1+d)*w
ld=(2-I*K/D)/z+(2+I*H/D)/(z+D)-I*w
identity('ingoing logarithmic derivative',ld*Delta-2*sp.diff(Delta,z)+I*Kr)
identity('conjugate reduction', Delta*(sp.diff(ld,z)+ld**2)-sp.diff(Delta,z)*ld+(Kr**2+2*I*sp.diff(Delta,z)*Kr)/Delta-8*I*w*r0-Q+2-(6-Q-10*I*w*r0))
identity('regular divisor',-beta/L-(3-I*K/d))
identity('Euler drift',beta+L*(alpha+2*L)-L*(3+I*H/d))
identity('midpoint cancellation', (z*ld).subs(z,-d)+(z*ld).subs(d,-d).subs(z,d))
j=sp.symbols('j')
identity('reduced W multiplier', D**4/(2*b*(4*H**2+D**2)*(4+H**2/d**2)*(d**4/4)*16*(D**2+K**2)*(D**2+4*K**2))-
 d**2/(8*b*(d*d+H**2)*(4*d*d+H**2)*(d*d+K**2)*(4*d*d+K**2)))
identity('infinity multiplier',(D**2+4*K*K)*(4+4*K*K/D**2)/(4*w**3*D**2*(4*w**2/(D**4*w**10)))-(D**2+4*K*K)*(D**2+K*K)*w**5/4)
s=(2*w-a*m)/d
R=1+d*z
P=(((R**2+1-d*d)*w-a*m-2*I*(R-1))**2+d*d/4)/(d*d*(z*z-1))+8*I*w*R-(E+(1-d*d)*w*w-2*a*m*w+sp.Rational(1,4)-4)
V=7*w*w-E-sp.Rational(1,4)+4*d*w*(w+I)*z+d*d*w*w*z*z
for sign in [1,-1]:
 V-=((s+sign*(2*w-2*I))**2+sp.Rational(1,4))/(2*(1-sign*z))
identity('Liouville contour partial fractions',V-P)
for u in [2,-2]:
 c=(x+1/x)/2;sh=(x-1/x)/2;Z=w*d*x/2;J=w*d/(2*x)
 U=E+sp.Rational(1,4)+(1-d*d-4-4*(sh/c)**2)*w*w+(w*d*c)**2+(s*s-sp.Rational(15,4))/c**2+2*u*w*d*sh+2*u*s*sh/c**2
 base=E-sp.Rational(31,4)-(14+d*d)*w*w/2
 identity('Whittaker comparison '+str(u),U-base-Z*Z-2*u*Z-((s+u*sh)/c)**2-(J-u)**2-(sp.Rational(1,4)+4*w*w)/c**2)
# Screen block in Rosen/Brinkmann coordinates. Use the full inverse to first order.
A1,A2,B1,B2,mu,Lam,k=sp.symbols('A1 A2 B1 B2 mu Lam k')
hh=lambda f,g:sp.Matrix([[f,g],[g,-f]])
F=hh(a,b);Fp=hh(A1,B1);Fpp=hh(A2,B2)
H2=hh(x,y)+sp.eye(2)*k
det=(sp.eye(2)+z*F+z*z*H2).det()
area=k-(a*a+b*b)/2
identity('area',sp.diff(sp.log(det),z,2).subs(z,0)/4-area)
identity('twist',sp.diff(w/det,z,2).subs(z,0)/2+2*w*area)
i1=sp.eye(2)-z*mu*F
Ric=-z*(mu+Lam)*(i1*Fpp).trace()/2+(i1*z*mu*Fp*i1*z*mu*Fp).trace()/4
identity('two-polarization Rosen + quadratic profile',sp.expand(Ric.subs(Lam,1-mu)).coeff(z,2)-mu*(a*A2+b*B2)-mu**2*(A1**2+B1**2)/2)
f=sp.Function('f')(z)
identity('generator flux',k*z*sp.diff(f,z)**2-f*sp.diff(k*z*sp.diff(f,z),z)-2*k*z*sp.diff(f,z)**2+sp.diff(k*z*f*sp.diff(f,z),z))
# Elementary scalar checks for the uniform proof.
def lt(name,x,y):
    assert x<y,(name,x,y)
    print("PASS",name,x.str(11) if hasattr(x,'str') else x,"<",y)
a=A('.949211779505');d=(1-a*a).sqrt();W=(1+d)/a
print('CENTER',a.str(20),d.str(16),W.str(16))
lt('soft d',abs(d-A('.31464')),A('.00001'))
lt('soft w',abs(W-A('1.38498')),A('.00001'))
lt('soft K',abs(4*d*W-A('1.7431'))+A('.000024'),A('.001'))
lt('soft J denominator',A('1e-6'),2*A('.685')*4*A('.314')**2*4*A('.314')**4/4*16*(4*A('.314')**2+A('1.742')**2)*(4*A('.314')**2+4*A('1.742')**2))
lt('soft contour',7+7*A('1.39')**2+A('.25')+16*A('.315')*A('1.39')*A('1.72')+16*A('.44')**2+((4*A('1.39')+2)**2+4+A('.5'))/6,50)
lt('soft trace',2*(50*pi/21).exp()+2*A(-17).exp(),5000)
lt('disk |d-d0|',(2*a+A('.0004'))*A('.0004')/(d+A('.3134')),A('.00122'))
lt('scaled frequency',A('.0004')/A('.9488'),A('.00043'))
lt('scaled product',(1+A('.00122')/d)*(1+A('.00043'))-1,A('.0044'))
lt('argument',A('.0044').asin(),A('.0045'))
lt('hyperbolic variation',A('.0045')/A('.0045').cos()**2,A('.0046'))
lt('taper factor',(1+A('.0045')*A('.9375'))**2-1,A('.0094'))
lt('Schwarzian',A('.0045')*A('7.5')/2+A('.75')*(A('.0045')*A('1.45'))**2,A('.018'))
lt('frequency lower edge',50,(2*pi*(2*(1+d)*A('.799')-2*a)/d-A('.001')).exp())
lt('low X',4*pi*a/d+A('.001'),38)
lt('slope exponent',52,4*pi*(1+d)/d)
lt('exterior Cauchy',A('2e-8')*A(8).exp()/(A('4e-4')-A('2e-8')),A('.15'))
lt('H below one',42+A('2.25')*110*(110/A('1.56e-10')).log()+220,9400)
lt('H above one',273+A('2.25')*450*(450/A('.156')).log()+900,9400)
lt('H exceptional',42+A('2.25')*49*(49/A('.039')).log()+98,1000)
lt('H unbounded',A(21)*13/12+A('2.25')*A('37.5')*(A('37.5')/A('.156')).log()+75,600)
tau=2*A('2e-8')/(A('.000399')-A('2e-8'))
lt('log change',tau*(9401+39+A(100).log()),1)
lt('exceptional change',tau*(1001+A(100).log()),A('.102'))
lt('large l quotient',(A('.52')+A(3)/60+A('1e-7'))**2+2*A('.52')*A('.315')+A('.52')/240,A('.70'))
lt('large l exponent',1+(A('32.6')+A('.316'))/15+A(19)/60,A('1.04')*A(30).log())
lt('soft comparison', (A('.52')*21+3)**2+2*A('.52')*A('.315')*441+A('.52')*21/4,A('.999')*21*22-90)
lt('thermal t=0',d/(2*(1-d)),A('.24'))
lt('optical prefactor',(1-d)/(2*pi*pi*d*d)*A('1.00001'),A('.36'))
lt('angular sum w<=1',13*sum(i*i for i in range(3,61))+1,10**6)
lt('angular sum 1..12',13*180*(180+12)**2+1,9*10**7)
lt('angular sum above 12',13*15*16**2+1,51000)
lt('high coefficient',A('.36')*4*2*2*4*51000,5*10**6)
lt('V frequency cost',A('5e6')*12**4*A(-60).exp()/(5-A(4)/12),A('1e-14'))
lt('dV frequency cost',A('5e14')*12**5*A(-60).exp()/(5-A(5)/12),A('1e-6'))
lt('optical auxiliary proof problematic imaginary term at x=1',1,abs((8/d)/A(1).cosh()*A(1).tanh()-4*d*A(1).sinh()))
for c in [A('.5114'),A('.5122')]:
 print('rate bounds',(-6*pi*c).str(14),(-6*pi*(c-A('1.7927555784597455'))).str(14))
