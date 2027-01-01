"""Supplementary exact coefficient checks for the analytic estimates."""
from sympy import symbols, sqrt, Rational as Q, I, pi, diff, cancel, expand, log, series, coth, factorial, Poly
def require(ok, detail):
    if not ok: raise ValueError(detail)
def zero(name,*expr):
    for value in expr: require(cancel(value)==0,(name,value))
    print("IDENTITY",name)
r,a,x,v,z,s,p,nu,l,k,j=symbols('r a x v z s p nu ell k j',positive=True)
# Affine occupation, thermal expansion and variation of a polarized tide.
u=symbols('u',positive=True)
gap=sqrt(1-x**2)
G1=pi*x*coth(pi*x/gap)*(1-3*x**2/4)
zero("small spin",series(G1,x,0,4).removeO()-1-(pi**2/3-Q(5,4))*x**2)
zero("sinh cubic",pi**2*Q(8,6)-2-(4*pi**2-6)/3)
zero("area conversion",2*(2*s)**(2*l+1)/s-4*(2*s)**(2*l))
# Conversion of jet normalizations. P represents the product of the square roots.
P=symbols('P',nonzero=True)
A=2**l*factorial(l-1)*P/factorial(2*l)
C=factorial(2*l+1)/(2**(l+1)*factorial(l)*nu*P)
zero("connection at the turning point",(A*2*nu*C).simplify()-(2*l+1)/l)
# Substitute the Gauss representation in the radial ODE, z=2s/(rho+s).
# D=4s^2(1-z)/z^2. The prefactor is z^p (1-z)^(i nu/(2s)) times a constant.
Y,U,V=symbols('Y U V')
mu=I*nu/s
def d(f):
    return diff(f,z)+U*diff(f,Y)+V*diff(f,U)+(p/z-mu/(2*(1-z)))*f
op=z**2*d((1-z)*d(Y))+(nu**2*z**2/(4*s**2*(1-z))-p*(p-1))*Y
zero("Gauss substitution",op-z*(z*(1-z)*V+(2*p-(2*p+1+mu)*z)*U-p*(p+mu)*Y))
# Euler phase and recurrence with the derivative weight.
rho,y,n=symbols('rho y n')
D=rho**2-s**2
phase=(log((rho-s)/(rho+s))/2-log(1-2*s*y/(rho+s)))/s
zero("Euler derivative",D*diff(phase,rho)-1+2*y*(rho-s)/(rho+s-2*s*y))
def ode(m):
    return expand(D*(D*m*(m+1)-2*rho*rho*m)+(nu**2-l*(l+1)*D)*rho**2)
L=l*(l+1)
zero("radial coefficients",ode(n).coeff(rho,4)-n*(n-1)+L,
     ode(n-2).coeff(rho,2)+s**2*(2*(n-2)**2-L)-nu**2,
     ode(n-4).coeff(rho,0)-s**4*(n-4)*(n-3),
     ((l+1+2*j)*(l+2*j)-L)-2*j*(2*l+1+2*j))
# Degree and radius majorants, by positive-coefficient polynomials.
def nonnegative(name,diff):
    f=Poly(expand(diff),k)
    require(all(b>=0 for b in f.all_coeffs()),name)
    print("NONNEGATIVE",name,f.as_expr())
l=k+2
nonnegative("degree ratio",l**4*(l+2)**6-(l+1)**10)
nonnegative("decreasing prefactor",(2*l+1)**2*(l+1)*(l+2)**2-(2*l+3)**2*l*(l+1)**2)
nonnegative("angular constant",9*l*(l+1)-2*(2*l+1)**2)
nonnegative("radial denominator",3*(l+1)*(3*l+2)-9*l*(l+1))
require(Q(3,4)+Q(2,16)<1 and Q(108*9*4,8*2*3)<200,"tail factors")
# Schwarzschild pole and the finite-distance expansion.
N=r**2*8*(6*r-10)
L0=6*log(1-2/r)+(12*r-20)/(r-2)**2
zero("axial reduction",N/((r-2)*2*r)**2-(12*r-20)/(r-2)**2,
     Q(1,8)*4*(r-2)*r*2/(12*pi*r**6)-(r-2)/(12*pi*r**5),
     series(L0.subs(r,1/x),x,0,3).removeO()-16*x*x)
zero("Schwarzschild normalization",Q(16,12)-Q(4,3))
# Uniaxial projection and leakage.
B=18*u**2-6
A=(9-21*u*u)/2
C=(3-15*u*u)/2
zero("tide eigenvalue test",B+A+C,(B-C)*(A-C)-144*u*u*(1-u*u)+Q(45,2)*(1+3*u*u)*(1-u*u))
F=(1-x*x)*(24-21*x*x+3*x**4)/10
zero("latitude and extremal constants",F-(Q(9,4)+Q(3,20))*(1-x*x)*(1-x*x/2)**2-Q(6,5)*((1-x*x)*x/2)**2,
     F.subs(x,Q(3,5))-Q(84144,78125),F.subs(x,Q(3,5))-Q('1.0770432'),F.subs(x,0)-Q('2.4'))
print('PASS supplemental identities')
