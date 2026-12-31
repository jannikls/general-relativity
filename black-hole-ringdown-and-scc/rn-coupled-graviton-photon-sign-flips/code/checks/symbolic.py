from sympy import *
def ck(name,u,v=0):
 assert cancel(u-v)==0,(name,factor(u-v))
 print('PASS',name)
r,q,b,L,w,d,z,e,mu=symbols('r q b L omega d z e mu')
f=1-2/r+q/r**2
U=L/r**2-b/r**3+4*q/r**4
ck('scalar',L/r**2+diff(f,r)/r,L/r**2+2/r**3-2*q/r**4)
ck('axial rotation',det(Matrix([[0,2*sqrt(q*mu)],[2*sqrt(q*mu),6]])-b*eye(2)),b*(b-6)-4*q*mu)
ck('Regge-Wheeler',U.subs({q:0,b:6}),L/r**2-6/r**3)
ck('metric diagonal',mu/r**2+2*f/r**2-diff(f,r)/r,U.subs({b:6,L:mu+2}))
c=(mu+2)/(2*e); W=c+e*f/(r*(r+e))
elim={q:(mu*e**2-6*e)/4}
V=f*U.subs({b:mu*e,L:mu+2})
ck('Darboux general including dipole',(W**2-c**2-f*diff(W,r)-V).subs(elim))
n=mu/2
varpi=n*r+3-2*q/r
wp=f*r*(2*n*r+3)/varpi**2+(n*r+1)/varpi
up=(2*n*r+3)*wp+varpi-n*r-1-2*n*r*r*f/varpi
ck('independent polar u,w',(V+2*f*diff(W,r)-f*(up+(3-mu*e)*wp)/r**3).subs(elim))
ck('coincident pole', (W.subs(q,-e*(2+e)).cancel().subs(r,-e)+c).subs(mu,-2/e-4))
k=symbols('k')
ck('Frobenius characteristic',k*(k-1)-2*k-4,(k+1)*(k-4))
a={-1:1,-2:0}
for i in range(5):
 rhs=(b-2*(i-1)*(i-3))*a[i-1]+((i-2)*(i-3)-L)*a[i-2]
 rhs=cancel(rhs.subs(L,2+b*(b-6)/(4*q)))
 if i!=4:a[i]=cancel(-rhs/(q*(i+1)*(i-4)))
 else:ck('no log obstruction',rhs)
ck('a1',a[1])
s,u,A,R,C=symbols('s u a r0 C')
cur=u**2*(1+A+s*s*R*A+2*s*C)-(s*s*R*(1+A)+A+2*s*C)
N=(R*(1+A)+s*s*A+2*s*C)/(s*s-1)
ck('affine subtraction/factorization',N.subs(C,solve(cur-u*u*(1-R),C)[0])-1/(u*u-1),(1-R)*(A-1/(u*u-1)))
ck('Hartle-Hawking to Unruh',((1+2*A)*(s*s+1)+4*s*C-2*(1-R)*(1+A))/(s*s-1),2*N+1)
D=diag(s,1/s); F=diag(1/u,u)
P=Matrix([[sqrt(1+A),sqrt(A)],[sqrt(A),sqrt(1+A)]])
tr=trace(D*P.inv()*F*P)
ck('trace extraction', ((u+1/u)/s-tr)/((s-1/s)*(u-1/u)),A-1/(u*u-1))
H=symbols('H')
# in u, psi''+alpha psi' + (...)psi = 0; v=sqrt(D)/r psi
D2=r*r-2*r+q
alpha=(r-1)/sqrt(D2)-2*sqrt(D2)/r
ck('Liouville C',L-b/r+H/r**2+sqrt(D2)*diff(alpha,r)/2+alpha**2/4,
   L+Rational(1,4)-(b+2)/r+(H+2*q)/r**2-(1-q)/(4*D2))
sig=symbols('sigma',positive=True)
def moment(j):return factorial(j)*zeta(j+1)/(2*pi)**(j+1)
powers=[]
for l,j,root in [(1,2,0),(2,1,8)]:
 # solve rational static boundary problem with unknown lower coefficients
 coeff=symbols('p0:'+str(l+2))
 y=(r**(l+2)+sum(a*r**i for i,a in enumerate(coeff)))/r
 eq=(diff(f*diff(y,r),r)-U*y).subs({q:1,b:root,L:l*(l+1)})
 y=factor(y.subs(solve(Poly(cancel(eq).as_numer_denom()[0],r).all_coeffs(),coeff,dict=True)[0]))
 N=limit(y/(r-1)**j,r,1)
 series=sum(rf(-j,k)*rf(j+1,k)*((1-z)/2)**k/(factorial(k)*rf(1-I*sig,k)) for k in range(j+1))
 ck('throat polynomial '+str(j),(z*z-1)*diff(series,z,2)+(2*z-2*I*sig)*diff(series,z)-j*(j+1)*series)
 c=expand(series).coeff(z,j)
 prob=factor(4*N*N*sig**(2*l+2)/(factorial2(2*l+1)**2*c*conjugate(c)))
 density=Poly(cancel((2*l+1)*sig*prob/4),sig)
 power=sum(a*moment(k[0]) for k,a in density.terms())
 print('ell,j,static,N,c,prob,density,moment',l,j,y,N,factor(c),prob,density,power)
 powers.append(power)
ck('summed coefficient',sum(powers),Rational(59,5544))
ck('Brown et al 3.9 conversion',(Rational(62848,2079)+Rational(3968+15872,1485))/4096,sum(powers))
print('moments',list(map(moment,[5,7,9])),'coefficient',(-sum(powers)/pi**2).evalf(60))
