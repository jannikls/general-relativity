"""Independent symbolic checks of orbit, angular expansion, scaling, and damping."""
import sympy as s
def eq(lhs,rhs=0):
    v=s.factor(lhs-rhs)
    assert v==0,v
r,a,h,p,M,k,t,S,g,K,w,j,O,eps,mu,C=s.symbols('r a h p M k t S g K w J Omega eps mu C',positive=True)
D=(r*r+a*a)*(1-h*r*r)-2*M*r
eq(D.diff(r).subs(M,s.solve(D,M)[0]),r-a*a/r-h*r*(3*r*r+a*a))
E=D.subs(M,s.solve(D.diff(r),M)[0])
eq(E,3*h*r**4-(1-h*a*a)*r*r+a*a)
eq((1-h*a*a)**2-12*h*a*a,(h*a*a-7+4*s.sqrt(3))*(h*a*a-7-4*s.sqrt(3)))
# triple limit roots 1,1,1,-3
a2=-3+s.sqrt(12)
eq(a2/(6+a2),7-4*s.sqrt(3))
R=(k*r*r-a)**2-D
Z=k*k+h
H=Z*r*(r-p)**2*(r+2*p)
eq(R-H, r*r*(3*Z*p*p-2*a*k-1+h*a*a)+2*r*(M-Z*p**3))
eq(H.diff(r,2).subs(r,p)/2,3*Z*p**2)
def red(expr):
    return s.factor(s.rem(s.expand(expr),S**2-t*(t+2),S))
Delta=(k*r*r-a)**2-H
d=Delta.subs(h,g*g/p**2-k*k).subs({k:K*g/p,a:p*g*(K*t*t+(1-t)*S)})
N=2*K*t*S-2*t*t-2*t+1
den=K*(1+t)-S
eq(red(d.subs(r,p*t)))
eq(red(d.diff(r).subs(r,p*t)+2*g*g*p*(1-t)*N))
eq(red(N.diff(K)*den-N*den.diff(K)),t-1)
eq(red((N-(1-t+S)*den).subs(K,1)))
eq((p*p+a*a+a*w)*(1+t*t)-2*((p*t)**2+a*a),(p*p-a*a)*(1-t*t)+a*w*(1+t*t))
eq(2*(1-t+s.sqrt(3)*t)-s.sqrt(3)*(1+t*t),(1-t)*(2-s.sqrt(3)+s.sqrt(3)*t))
print('orbit, sharp rotation supremum, inner sign and inequality OK')
u,z=s.symbols('u z')
B=(1-u*u)*(1+h*a*a*u*u)
num=j+a*O*u*u
C0=2*j*a*O+(1-h*a*a)*j*j
eq(num**2-j*j*B,C0*u*u+((a*O)**2+h*a*a*j*j)*u**4)
eq(((num-a*eps*z*(1-u*u))**2-num**2)/B/eps+2*a*j*z,(-2*a*z*(a*O-h*a*a*j)*u**2+eps*a*a*z*z*(1-u*u))/(1+h*a*a*u*u))
eq(((r*r+a*a)*O-a*(j+a*O)).subs(O,j*k),j*(k*r*r-a))
l=s.symbols('l')
V=j*j*R
W=2*j*(k*r*r-a)*(r*r+a*a)*z+eps*(r*r+a*a)**2*z*z-D*(l+eps*mu*mu*r*r)
eq((j*(k*r*r-a)+eps*z*(r*r+a*a))**2-D*(j*j+eps*l+eps**2*mu**2*r*r),V+eps*W)
q=s.symbols('q')
P=s.Function('P')(q)
U=s.Function('U')(q)
eq(((s.sqrt(P)*U).diff(q)/P).diff(q)*s.sqrt(P),U.diff(q,2)+(P.diff(q,2)/(2*P)-3*P.diff(q)**2/(4*P**2))*U)
print('angular excess, translated perturbation, radial and Liouville equations OK')
# signed root with Z=M/p^3, Dp=w^2
root=j*(r-p)*s.sqrt(M*r*(r+2*p)/p**3)
ip2=j*w*w*s.sqrt(3*M/p)
eq(w*w*root.diff(r).subs(r,p),ip2)
W0=2*j*w*(p*p+a*a)*z-w*w*(s.sqrt(C)-2*a*j*z)
zs=s.solve(W0+s.I*ip2,z)[0]
eq(-s.im(zs),w*s.sqrt(3*M/p)/(2*(p*p+a*a+a*w)))
y,theta=s.symbols('y theta',real=True)
d=-s.I*s.exp(2*s.I*theta)
v=s.exp(-d*y*y/2)
eq(-v.diff(y,2)-s.exp(4*s.I*theta)*y*y*v,d*v)
print('P(0)^(-2) =',ip2,'z* =',zs,'Gaussian and -Im(z*)=lambda/2 OK')
