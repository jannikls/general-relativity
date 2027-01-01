"""Exact cross-checks, independent of all upstream scripts."""
import sympy as S
from sympy import I, Matrix, Rational as Q, symbols, diff, eye, factorial, pi
print(S.__version__,'verification')
def check(name,*expr):
    for e in expr:
        if S.cancel(e)!=0:raise ValueError((name,S.factor(e)))
    print('EXACT',name,len(expr))
c,b,t,B,A,M,w=S.symbols('chi b t B A M omega',positive=True)
z,eta,h,l,j=symbols('z eta h ell j')
D=z*(1+z)
n=l+h
# Conjugate the ODE on a monomial and read both bands.
dlog=(-h*(1+2*z)+I*eta)/D+j/z
U=D*(diff(dlog,z)+dlog**2)+(h+1)*(1+2*z)*dlog+(eta**2+I*h*eta*(1+2*z))/D-(l-h)*(l+h+1)
check('radial monomial bands',U-j*(j-h+2*I*eta)/z+(n-j)*(j+1+l-h))
# Solve the entire polynomial by linear system with top coefficient one.
for h in (1,2):
    for l in range(h,6):
        n=l+h
        co=symbols('f0:'+str(n))
        F=z**n+sum(f*z**k for k,f in enumerate(co))
        O=D*diff(F,z,2)+((1-h)*(2*z+1)+2*I*eta)*diff(F,z)-n*(l-h+1)*F
        sol=S.solve(S.Poly(O,z).all_coeffs(),co,dict=True)[0][co[0]]
        check(f'h={h} l={l} modulus',sol*sol.subs(eta,-eta)-
              (factorial(l-h)/factorial(2*l))**2*S.prod(k*k+4*eta**2 for k in range(1-h,l+1)))
# Rebuild the generator powers at l=h and the Schwarzschild limits.
for h,target,angle in [(1,t*(t*t+b*b)/3,4*pi/3),(2,2*t*(t*t+b*b)*(t*t/4+b*b)/45,16*pi/5)]:
    amplitude=S.prod(2*(I*t+k*b) for k in range(1-h,h+1))/factorial(2*h)/(2*B)**h
    power=B*angle*amplitude*S.conjugate(amplitude)/(2*h*pi)
    if h==2:power*=B**2/(t*t+b*b)
    check(f'absolute h={h}',power*B/(2*t)-target)
    print('CENTRAL',h,S.limit(target*S.coth(pi*t/b),t,0,dir='+'))
    page=16*M**2*w**2*(2*M*w)**(2*h)/S.factorial2(2*h+1)**2
    check('Schwarzschild greybody',page-([0,Q(64,9),Q(256,225)][h])*(M*w)**(2*h+2))
check('heating and quadrupole rescaling',Q(16,45)*M**6/(8*pi*M)-9*Q(1,72)*16*M**5/(45*pi))
# Validate the even hypergeometric basis used for numerical sums.
# rho=r-1, z=b^2/rho^2, mu=i*a*m/b. Multiply the ODE by rho^p / (1-z)^(mu/2).
p,mu=symbols('p mu')
Y,Y1,Y2=symbols('Y Y1 Y2')
def euler(y):
    return (-p+mu*z/(1-z))*y-2*z*(diff(y,z)+Y1*diff(y,Y)+Y2*diff(y,Y1))
op=(1-z)*(euler(euler(Y))-euler(Y))+2*euler(Y)-(mu**2*z/(1-z)+p*(p-1))*Y
aa=(p+mu)/2
bb=aa+Q(1,2)
check('even Gauss basis',op-4*z*(z*(1-z)*Y2+(p+Q(1,2)-(aa+bb+1)*z)*Y1-aa*bb*Y))
def limEuler(y):return -p*y-2*z*(diff(y,z)+Y1*diff(y,Y)+Y2*diff(y,Y1))
op=limEuler(limEuler(Y))+limEuler(Y)-(4*z+p*(p-1))*Y
check('extremal 0F1 basis',op-4*z*(z*Y2+(p+Q(1,2))*Y1-Y))
# Kerr stationary Green identity evaluated on the basis of first jets.
r,x,a,m,L,J=symbols('r x a m L J')
d=r*r-2*M*r+a*a
q=1-x*x
k=I*a
H=d-a*a*q
sigma=r*r+a*a*x*x
# Vary angular orders independently. Use matrices acting on (R,F) and (Y,U).
def swap(P):
    return P.xreplace({a:-a,L:J})
N=Matrix([[0,-k],[1,0]])/(r+k*x)
Ar=Matrix([[0,1/d],[L-a*a*m*m/d,0]])
Ax=Matrix([[0,1/q],[m*m/q-L,0]])
def R(P):return P.diff(r)+Ar.T*P
def X(P):return P.diff(x)+P*Ax
E=1-2*M/(r+k*x)
f=H/sigma
res=f*(R(d*R(N))+X(q*X(N))-m*m*(1/q-a*a/d)*N)-d*diff(E,r)*R(N)-q*diff(E,x)*X(N)
check('Ernst matrix',*res)
# Kinnersley factorization
psi=swap(N)
row=Matrix([k*m,1])
col=Matrix([[-m,-1]])
check('phi0 matrix',*(-q*X(psi)-m*psi-k*q*(R(psi)+k*m/d*psi)-(r+k*x)*f/d*row*col))
tw=2*M*a*x/sigma
check('adjoint',diff(d*diff(tw,r)/f**2,r)+diff(q*diff(tw,x)/f**2,x))
def tensor(A,B):return S.kronecker_product(A,B)
green=d/f*(tensor(R(N),psi)-tensor(N,swap(R(N))))-I*d*diff(tw,r)/f**2*tensor(N,psi)
# Rows RS RG FS FG. Columns YZ YV UZ UV.
surface=Matrix([[k*m*m,0,0,-k*d/H],[0,0,-d/H,0],[0,d/H,0,0],[-k*q/H,0,0,0]])
total=surface.diff(x)+surface*(tensor(Ax,eye(2))+tensor(eye(2),swap(Ax)))
diag=Matrix([0,1,-1,0])*Matrix([[m*m,0,0,1]])/q
check('all Green-current coefficients',*(green-total-diag))
# Fourth derivative from the homogeneous Taylor polynomial, along a basis and sums.
X0,Y0,Z0=eye(3).columnspace()
def tide(n,e):
    def along(h):
        y,u=symbols('y u')
        delta=y*h+u*e
        t=2*n.dot(delta)+delta.dot(delta)
        val=sum(S.binomial(-Q(1,2),j)*t**j for j in range(2,5))
        return 2*val.expand().coeff(y,2).coeff(u,2)
    return Matrix(3,3,lambda i,j:(along(eye(3)[:,i]+eye(3)[:,j])-along(eye(3)[:,i])-along(eye(3)[:,j]))/2)
for n,e,expected in [(Z0,Z0,0),(Z0,X0,Q(8,13)),(X0,X0,6),(X0,Y0,Q(98,13)),(X0,Z0,Q(50,13))]:
    T=tide(n,e)
    W=T[2,2]**2*Q(3,2)
    frac=8*(1-W/(T*T).trace())
    check('quadrupole '+str(list(T.diagonal()))+' /pi='+str(frac),frac-expected,T.trace(),*(T-S.diag(*T.diagonal())))
u=symbols('u')
C=(3-15*u**2)/2
check('no hidden uniaxial degeneracy',(18*u**2-6-C)*((9-21*u**2)/2-C)-144*u**2*(1-u**2)+45*(1+3*u**2)*(1-u**2)/2)
# Reconstruct the meridional gradients using normalized tail of the even radial solution.
y,p0,t0=symbols('eps shift azimuth',real=True)
v=S.sqrt(1-x*x)
d=1-2*y+c*c*y*y
s=1+(c*x*y)**2
out=[]
for l,m,Y in [(1,1,v),(2,1,v*x),(2,2,v*v)]:
    R=(y/(1-y))**(l+1)
    F=-d*diff(R,y)
    Phi=-(F*Y-I*c*R*(1-x*x)*diff(Y,x))*y/(l+1)/(1+I*c*x*y)
    amp=-(x/2+y*p0)*S.sqrt(d/s)*y*y*diff(Phi,y)-v*v*y/S.sqrt(s)*diff(Phi,x)
    series=S.series(amp,y,0,5).removeO().expand()
    check('leading cancellation',series.coeff(y,3))
    out.append(S.simplify(series.coeff(y,4)))
check('proper displacement leakage amplitudes',out[0]-v*(x/2-2*p0+I*c*Q(3,2)*(1-x*x/2)),out[1]+v*(1-x*x/2),out[2]-v*v*x/2)
def pref(l,m):
    harm=Q((2*l+1)*factorial(l-m),factorial(l+m))*(diff(S.legendre(l,x),x,m))**2
    return (2*l*(l+1)*Q(2**l,l*(2*l+1)*S.binomial(2*l,l))**2)*harm*S.prod(1+c*c*Q(m*m-j*j,j*j) for j in range(1,l+1))
u=S.cancel(pref(2,1)/pref(1,1)/x**2)
w=S.cancel(pref(2,2)/pref(1,1))
check('angular strength',u-Q(3,20)*(4-3*c*c),w-Q(3,20)*(1+3*c*c))
sq=out[0]*out[0].xreplace({I:-I})+u*out[1]**2+2*w*out[2]**2+t0**2
limit=S.cancel(sq.subs(c,1))
minimum=limit.subs({p0:x/4,t0:0})
check('stationarity and positive remainder',limit-minimum-t0**2-4*(1-x*x)*(p0-x/4)**2)
check('non-universal floor',minimum-(1-x*x)*(24-21*x*x+3*x**4)/10,minimum.subs(x,Q(3,5))-Q(84144,78125))
print('PASS independent symbolic')
