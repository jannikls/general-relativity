"""Exact check in independent Q,r,Delta,u,y. No interpolation or numerical zero test."""
import sympy as s
import sys
if not __debug__: raise RuntimeError("assertions required")
print(sys.version.split()[0], 'SymPy', s.__version__,flush=True)
d,h,Q,y,u=s.symbols('d h Q y u',real=True)
q=Q**2; D=1-q; r=h+1; v=h+D; A=d+D-h*h
S=r*r+A; w=D*y; C=3/(2*Q); L=Q*u+C; b=2*Q/D
P=S+2*q*d/D; I=s.I
def der(x):
    return s.diff(x,h)+2*h*s.diff(x,d)
def check(name,*expr):
    for e in expr:
        if s.expand(e)!=0 and s.cancel(e)!=0: raise ArithmeticError((name,str(s.expand(e))[:240]))
    print('PASS',name,len(expr),flush=True)
a=2*Q*y*v+I*(C-L); g=2*Q*y*v+I*(C+L)
H=4*h-2*I*w*P
K=L**2-4*q*y**2*A
det=-(3*h/2-I*w*P)**2-d*a*g
check('principal, full determinant, skew, logarithmic derivative',
    P**2-d*(b*v)**2-S**2-A*b**2*d,
    det-(w**2*S**2-K*d+3*I*w*(h*S-2*r*d)+C**2*d-9*h*h/4),
    3*h*P-2*C*b*v*d-3*(h*S-2*r*d), S**3*der(d/S**2)-2*(h*S-2*r*d))
# Explicit polynomial normal form (same coordinate choice as Flux.lean).
T=d+D*(D+2*h+1); st=D*S; F=st**2+q*A*d
aa=2*d*q*(2*T-q*d)*u**2+4*d*(3*T-2*q*d)*u+8*D*(-D*h**2+D*d-2*h**3-h**2+3*h*d+d)
ac=-8*(F*T+q*A*d*st)
bb=d*u*(q*u**2+3*u+2)
bc=-4*F*u+4*(-2*D**3*h-6*D**2*h**2-2*D**2*h*d-2*D**2*h+2*D**2*d-4*D*h**3-
    2*D*h**2*d-2*D*h**2+4*D*h*d+2*D*d**2+D*d+h**2*d-d**2)
ii=-2*d*q*v*u**2-4*(h*(T+D*d)+D*d)*u-4*D*d
ic=8*v*F
ee=-2*(T-2*q*d)*u**2+4*d*u
ec=-8*(F-A*st)
B=s.expand(aa*y+ac*y**3); M=s.expand(Q*d*(bb+bc*y**2+I*(ii*y+ic*y**3)))
E=s.expand(q*d**2*(ee*y+ec*y**3))
# Independently recover the first row of the third derivative map in w,w-sharp.
p,m=1,0
n=2*h-I*y*(2*st+2*q*d)
for j in range(3):
    p,m=map(s.expand,(d*der(p)+g*m+(n-2*j*h)*p,d*der(m)+d*a*p+(n-H-2*j*h)*m))
check('third derivative and Hermitian completion',s.conjugate(p)-I*B,s.conjugate(m)-I*M,
      d*der(p)+g*m-g.conjugate()*I*M, d*der(m)+d*a*p-H*m-g.conjugate()*I*E)
check('flat section directly from original system',d*der(B)+2*s.re(M*g.conjugate()),
      d*der(M)+d*B*a.conjugate()+E*g-M*H.conjugate(),d*der(E)-8*h*E+2*d*s.re(M*a))
X=K; gg=1/Q-2*Q
N=(L-C)**2*(X-C**2+2)**2-4*q*y**2*A*(X**2-(2*C**2-gg**2)*X-
   gg*(3/q-2)*L+s.Rational(117,16)/q**2-3/q-3)
check('physical minus determinant',s.re(M)**2+s.im(M)**2-B*E-d**4*(16*q*w*w+N))
def top(x):
    return sum(
        c*y**i*u**j for (i,j),c in s.Poly(x,y,u).terms() if i+j==3)
F3=4*w**2*S**2-d*(q*u**2-4*q*A*y**2)
E3=4*w**2*S**2-3*d*(q*u**2-4*q*A*y**2)
check('cubic part at lambda=Q*u+C',top(B)+w*(F3*P+E3*S),
      top(M)+d*F3*(Q*u-I*b*w*v),top(E)+w*d*(F3*P-E3*S))
Ar=s.Symbol('Ar',real=True)
print('r degrees', [s.degree(x.subs(d,h*h+Ar-D),h) for x in (B,M,E)])
print('total degrees in y,u',[s.Poly(x,y,u).total_degree() for x in (B,M,E)])
# Asymptotic normalizations used in PROOF, independently including lower homogeneous degrees.
beta=2*q/D
subrad=lambda x:s.Poly(s.expand(x.subs(d,h*h+Ar-D)),h)
check('horizon B11 and vanishing offdiagonal and 22',
      B.subs(d,0)+8*w*(2*r-q)*(h*h+w*w*(2*r-q)**2),M.subs(d,0),E.subs(d,0))
ia,im,ie=[subrad(x).LC() for x in (B,M,E)]
check('infinite Z flux leading matrix and incoming value',
      ia+4*w**3*(2+beta),im-4*I*b*w**3,ie+4*w**3*beta,
      ia+im*(-I*Q)+im.conjugate()*(I*Q)+ie*q+8*D*w**3)
# Stationary root and factorization identities behind the independent leading cover
R,t=s.symbols('R t')
qR=(R*(3-R)-Ar*(1+1/R))/2
De=1-2*t+(Ar+qR)*t*t; S0=1+Ar*t*t; U=t*t*De/S0**2
W=2*R*(R*R+Ar)/(R-1)
N0=1+2*R*t+(R**2-2*(R**2+Ar)/(R-1))*t*t
V=1+(R-3)*t-Ar*t*t/R
check('leading cover root and derivatives',
      s.cancel(1-W*U-(1-R*t)**2*N0/S0**2),
      s.cancel(s.diff(U,t)-2*t*(1-R*t)*V/S0**3))
