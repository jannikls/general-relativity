if not __debug__: raise SystemExit("Unoptimized Python required")
"""SymPy mode current including spin drift, shear and the polar derivative."""
if not __debug__: raise RuntimeError("no optimization")
import sympy as S
from sympy import I,diff,expand,cancel
r,u,a,M,m,w,s,R=S.symbols('r u a M m w s R',real=True)
A=r*r+a*a; X=1-a*a; B=(1-u*u)*(1-a*a*u*u); D=A*(1+r*r)-2*M*r
Sigma=r*r+a*a*u*u
P=a*X/A; W=D/A**2
J=m*X*Sigma/A-s*B.diff(u)/2
H=1-a*a*(1-u*u)**2*W/B
Y=-I*(w-P*m)
C=D.diff(r)/A-4*r*W
def dx(f):return D/A*diff(f,r)
V=18*W*Sigma-D.diff(r)**2/A**2-r*D*D.diff(r)/A**3-(a*a-2*r*r)*W**2
assert cancel(dx(dx(S.sqrt(A)))/S.sqrt(A)-r*D*D.diff(r)/A**3-(a*a-2*r*r)*W**2)==0
assert cancel(C-dx(W)/W)==0
assert cancel(a*(1-u*u)*Y+I*J+I*(a*(1-u*u)*w-X*m+s*B.diff(u)/2))==0
assert cancel(P*m-a*(J+s*B.diff(u)/2)/Sigma)==0
assert cancel(dx(P)*m+2*r*a*W*(J+s*B.diff(u)/2)/Sigma)==0
assert cancel(H-X*r*r/A-2*M*a*a*r/A**2-a*a*W*(1-(1-u*u)**2/B))==0
q=R*R
Dh=D.subs(M,(q+a*a)*(1+q)/(2*R))
assert cancel(Dh-(r*r-q)**2-(r-R)*((1+a*a+2*q)*r+(q*q-a*a)/R))==0
# Check the compactification used for every tensor certificate.
x,y,t=S.symbols('x y t')
den=1+y*x*x
wb=(den*(x*x+q)-(1+y)*(1+q)*x**3)/den**2
cb=-2*x*(1-y*q)/den+(1+y)*(1+q)*x*x*(3-y*x*x)/den**2
jb=cb+4*wb/x
vb=18*(q/x**2+q*y*t)*wb-jb**2-jb*wb/x-(y-2/x**2)*wb**2
for left,right in [(W*q,wb),(C*R,cb),(q*V,vb)]:
    assert cancel(left.subs(M,(q+a*a)*(1+q)/(2*R)).subs({r:R/x,a:R*S.sqrt(y),u:S.sqrt(t)})-right)==0
# Differentiate a formal complex two-jet (including radial dependence of the multiplier).
g,d,e,c,k,h,v,omega1,drift,real0,imag0,db=S.symbols('g d e c k h v omega1 drift real0 imag0 db',real=True)
F,Fx,Fxx,Fu,Fuu=[S.Symbol(n+'r',real=True)+I*S.Symbol(n+'i',real=True) for n in ('F','Fx','Fxx','Fu','Fuu')]
norm=lambda f:f*S.conjugate(f)
real=lambda f:(f+S.conjugate(f))/2
Z=g-I*d; mult=g-I*(d+e)
# h=H, k=sqrt(W/B) J, c=v*k (with any extra imaginary X term for e=0)
base=Fxx+W*(B*Fuu+B.diff(u)*Fu)
# Fu is a formal symbol, so its derivative is represented by Fuu.
L=base+(-h*Z**2+2*I*c*Z-k*k+drift*Z+real0+I*imag0)*F
fluxdiv=real(S.conjugate(mult*F)*base+S.conjugate(mult*Fx+I*omega1*F)*Fx+W*B*norm(Fu)*S.conjugate(mult))
energy=norm(Fx)+W*B*norm(Fu)+(h*(g*g+d*d+2*d*e)+2*c*e+k*k)*norm(F)
remainder=real(S.conjugate(mult*F)*(drift*Z+real0+I*imag0)*F)-real(S.conjugate(I*omega1*F)*Fx)
assert cancel(real(S.conjugate(mult*F)*L)-fluxdiv+g*energy-remainder)==0
speed=S.Symbol('speed',real=True)
scale=1/(1+v*speed)
ec=energy.subs({e:0,h:1-v*v})
eb=energy.subs({e:-speed*scale*k,c:v*k,h:1-v*v})
assert cancel(eb-scale*(ec+speed*(v*ec-2*(v*k*k+(1-v*v)*d*k)*norm(F))))==0
print('compact potential and drift, Hawking-Reall factor, full differentiated energy current OK')
# Reassemble the full balanced equation independently at both spins.
K=A*w-a*X*m
U=a*w*(1-u*u)-X*m
c0=a*(1-u*u)*W*J/B-2*s*a*u*W
def pot(D,T,z):
    return -(T+s*diff(D,z)/2)**2/D+2*s*diff(T,z)+3*diff(D,z,2)/2
raw=W*(pot(D,I*K,r)+pot(B,U,u))-dx(dx(S.sqrt(A)))/S.sqrt(A)
claimed=-H*Y**2+2*I*c0*Y-W*J**2/B+s*C*Y+4*s*W*(I*r-a*u)*m*P+V
for spin in [-2,2]:
    assert cancel(S.together((raw-claimed).subs(s,spin)))==0
    assert cancel((R*Dh.diff(r).subs(r,R)/A.subs(r,R))-(q*(1+3*q)-a*a*(1-q))/(q+a*a))==0
assert cancel(real(S.conjugate(mult*F)*Fx)+real(S.conjugate(mult*F)*(-Fx)))==0
print("balanced to tortoise equation, horizon derivative and paired infinity flux OK")
