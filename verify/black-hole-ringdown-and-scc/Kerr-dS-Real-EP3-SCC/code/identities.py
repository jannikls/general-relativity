"""Cross-check the implemented coefficients, geometry, barrier and inequality."""
if not __debug__: raise RuntimeError("no optimization")
import sympy as s
import model
x,c,a,m,b,h,L,w,z,u=s.symbols('x c a m b h L w z u',positive=True)
d=x+c+1
r=z+1
X=1+a*a*h
D=-h*(r-x)*(r-1)*(r-c)*(r+d)
sig=s.I*w
Y,P,V=model.radial(x,c,d,a*a,h,b,sig,s.I*m*a*X,L)
def poly(A):return sum(v*z**i for i,v in enumerate(A))
assert s.expand(D-z*poly(Y))==0
K=s.I*((r*r+a*a)*w-a*m*X)
# use placeholder for F after deriving relation, limit intermediate expansion
F=2*K.subs(z,0)/Y[0]
W=K-F*poly(Y)
assert s.cancel(poly(P)-D.diff(z)-2*W)==0
assert s.cancel(poly(V)-W.diff(z)+F*(W+K)/z+L+b*h*r*r)==0
assert s.cancel((W+K).subs(z,0))==0
assert s.cancel((W-K).subs(z,c-1))==0
print("radial coefficients and event/cosmological signs OK")
B=(1-u*u)*(1+h*a*a*u*u)
J=a*w*(1-u*u)-m*X
for sign in [1,-1,0]:
    al,p,l,q,t=model.angular(a*a,h,b,a*w,sign*m,L,s.I,s.Rational(1,2))
    W=(p*u+l*u**3-B.diff(u))/2
    assert s.expand(B*(q+t*u*u-W.diff(u)-L+b*al*u*u)-W**2+J.subs(m,sign*m)**2)==0
    assert s.expand(W.subs(u,1)-abs(sign)*m*B.diff(u).subs(u,1)/2)==0
print("angular coefficients both signs and axis OK")
H=s.symbols('H')
A=(d*d+x*x+c*c+1)/2
M=h*(x+1)*(x+c)*(1+c)/2
assert s.expand(D-((r*r+a*a)*(1-h*r*r)-2*M*r+h*x*c*d-a*a)-r*r*(h*(A+a*a)-1))==0
for y,sign,g in [(x,-1,(1-x)*(c-x)*(x+d)),(1,1,(1-x)*(c-1)*(1+d)),(c,-1,(c-x)*(c-1)*(c+d))]:
    assert s.expand(D.diff(z).subs(z,y-1)-sign*h*g)==0
print("Vieta and three horizon derivatives OK")
r,p,k,M=s.symbols('r p k M',positive=True)
D=(r*r+a*a)*(1-h*r*r)-2*M*r
V=(k*r*r-a)**2-D
assert s.expand(V-(k*k+h)*r*(r-p)**2*(r+2*p)
 -r**2*(3*p*p*(k*k+h)-2*k*a-1+h*a*a)-2*r*(M-p**3*(k*k+h)))==0
t,K,g,S=s.symbols('t K g S',positive=True)
N=2*K*t*S-2*t**2-2*t+1
A=K*t*t+(1-t)*S
Delta=(k*r*r-a)**2-(k*k+h)*r*(r-p)**2*(r+2*p)
assert s.simplify(Delta.diff(r).subs(h,g*g/p**2-k*k).subs({a:g*p*A,k:K*g/p,r:t*p})+2*g*g*p*(1-t)*N)==0
def reduceS(y):return s.rem(y,S**2-t*(t+2),S)
assert reduceS(s.diff(N,K)*(K*(1+t)-S)-N*(1+t))==t-1
assert s.expand(reduceS(N.subs(K,1)*(1+t+S))-(1-t+S))==0
assert s.expand(2*(1-t+s.sqrt(3)*t)-s.sqrt(3)*(1+t*t)-(1-t)*(2-s.sqrt(3)+s.sqrt(3)*t))==0
print("photon factorization, derivative and strict inequality identities OK")
