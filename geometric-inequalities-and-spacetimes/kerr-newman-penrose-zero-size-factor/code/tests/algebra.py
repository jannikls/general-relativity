"""Remote algebra and independent integrals. No imports from target."""
if not __debug__:raise SystemExit("Assertions required")
from sympy import exp, symbols, diff, cancel, factor, Rational as R, integrate, sin, cos, pi, Matrix, trigsimp
import flint
def verify(name,v):
    ans=cancel(v)
    if ans!=0:ans=cancel(v.rewrite(exp).expand())
    assert ans==0,(name,factor(ans))
    print(name,'residual zero')
en,es,ep,bn,bs,bp,L=symbols('en es ep bn bs bp L')
E=Matrix([en,es,ep]);B=Matrix([bn,bs,bp]);eta=Matrix([0,0,L])
verify('Killing/Maxwell divergence',2*E.cross(B).dot(eta)+eta.cross(B).dot(E)-eta.cross(E).dot(B))
a,b,c,h,Z,Z2,S,A,V,K,r,W,z,v=symbols('a b c h Z Z2 S A V K r W z v')
verify('trace-free projection',(a-(a+b)/2)**2+(b-(a+b)/2)**2+2*c*c-(a-b)**2/2-2*c*c)
verify('graph loss',A-h*(h-Z)+h*h*Z2/4-(A-h*h/2+h*Z+h*h*(Z2-2)/4))
ric=(S-2*K+h*h/2-A)/2
verify('Gauss sign',h*h-2*(A+h*h/2)-2*ric-(2*K-S-A-h*h/2))
Wp=-2*b+2-S-W/2+A
verify('charged BV density',(2-W/2-Wp-2*z*v)-(2*b+S-A-2*z*v))
t,y,u,p,j,e,N,d,F,f,m,q,x=symbols('t y u p j e N d F f m q x')
verify('dual square',2*(j-e)**2/N+4*d*e-16*z*v*d*d*f-4*d*j+2*d*d*(N+8*z*v*f)-2*(j-e-N*d)**2/N)
verify('gradient slack',(1/(4*u)+2*h)*y*y+2*p*y+4*u*p*p/(1+8*u*h)-((1+8*u*h)*y+4*u*p)**2/(4*u*(1+8*u*h)))
verify('shear determinant',16*a*(a*h*h+p*h*x/2+b*x*x)-(4*a*h+p*x)**2-(16*a*b-p*p)*x*x)
verify('shift denominator',(1+a*v)**2-b*v*v-v*((1+a)**2-b)-(1-v)*(1-a*a*v+b*v))
g=t/sin(t)**2-cos(t)/sin(t);H=(t/sin(t))**2-1
verify('Dido slope',trigsimp(diff(H,t)-t*diff(g,t)))
verify('Dido ratio',trigsimp(2*H-t*g-t**3*diff((1-t*cos(t)/sin(t))/t**2,t)))
verify('arc endpoints',trigsimp(2*t*(cos(t)**3/sin(t)-sin(t)**3/cos(t))-4*t*cos(2*t)/sin(2*t)))
M=((1+z)/2)**2+j*j
verify('outer root',M*(M-z)-j*j-((1+z)/2-M)**2)
verify('BKS gap',M-(z+p)/2-(1-p)**2/4-(z*z+4*j*j-p*p)/4)
D=r*r-2*m*r+a*a+q*q
C=r*r+a*a
sigma=r*r+a*a*x*x
U=C*C-a*a*D*(1-x*x)
shift=-a*(2*m*r-q*q)/U
komar=diff(shift,r)*U**2*(1-x*x)/8/sigma**2
electric=q*C*x/sigma;magnetic=q*r*a*(1-x*x)/sigma
em=(magnetic*diff(electric,x)-electric*diff(magnetic,x))/4
verify('horizon Maxwell density',em-q*q*r*a*C*(1+x*x)/(4*sigma**2))
total=cancel(komar+em).subs(q**2,2*m*r-C)
verify('KN horizon boundary primitive',total-a*m/2-a*(a*a*(m+r)-m*r*r+r**3)*diff((x-x**3)/sigma,x)/4)
b=(1+q*q)/2
V=1-2*b/r+q*q/r**2
J=3*(j-2*q*y/3)**2/r**4+2*y*y/(3*r**2)
Y=q*j/(b*r)
verify('pointwise RN optimizer',diff(J,y).subs(y,3*q*j/(r*r+2*q*q)))
verify('pointwise RN integral density',J.subs(y,3*q*j/(r*r+2*q*q))-3*j*j/(r*r*(r*r+2*q*q)))
verify('radial EL',diff(J,y).subs(y,Y)-diff(2*V*diff(Y,r)/3,r))
integrand=cancel((J.subs(y,Y)+V*diff(Y,r)**2/3).subs(r,1/x)/x**2)
verify('radial value',integrate(integrand,(x,0,1))-j*j/(1+q*q))
Y=(1-x)*(1-z*x)
verify('RN derivative',-x*diff(Y,x)/2-(1-Y-z*x*x)/2)
P,G,O,Op,Gp,mc,n=symbols('P G O Op Gp mc n')
Yp=(1-Y-z*x*x)/2
lhs=64*(Yp+Op)-4*Gp
rhs=32-2*P-2*z*x*x*(16-n/2)-32*(Y+O)+2*G
verify('cutoff BV cancellation',((lhs-rhs)/2-(P-z*x*x*n/2-G-2*Gp-64*mc)).subs(Op,-2*mc-O/2))
verify('adjoint supersolution',1-Y-z*x*x/2-x/2-x*((1-z)/2+3*z*(1-x)/2))
verify('width penalty',R(3,2)*(4*x)**2+256*x*x/4-88*x*x)
verify('tails deficit',-4*pi*c*(R(4,15))**2/(64*pi)+c/225)
# Integrate the horizon densities by certified Acb quadrature, without moment reduction.
from flint import acb, arb, fmpq,ctx
ctx.threads=1
for bits in (256,512):
    ctx.prec=bits
    for A,Q in [(10,50),(5,95),(40,60),(60,75),(50,0),(1,99),(99,1),(-50,30)]:
        a=arb(fmpq(A,100));q=arb(fmpq(Q,100));r=1+(1-a*a-q*q).sqrt();C=r*r+a*a
        def em(x,analytic):
            return q*q*r*a*C*(1+x*x)/(4*(r*r+a*a*x*x)**2)
        def grav(x,analytic):
            Dp=2*(r-1)
            return a*(1-x*x)*(C*(4*r*C-Dp*a*a*(1-x*x))-2*C*C)/(8*(r*r+a*a*x*x)**2)
        E=acb.integral(em,-1,1);K=acb.integral(grav,-1,1)
        assert abs(E+K-a)<arb(2)**(30-bits) and (E+K-a).contains(0)
        print(bits,A,Q,'E/a',(E/a).real.str(17),'K/a',(K/a).real.str(17))
print('algebra and quadrature PASS')
