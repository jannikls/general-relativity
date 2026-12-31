"""Polynomial ansatz, raw Kerr limits, normal form and channel checks. No target imports."""
import sympy as m
from sympy.polys.matrices import DomainMatrix
x,l,k,u,E,z,w,r,a,q,t=m.symbols('x l k u E z w r a q t')
c=m.Rational(3,2)
def zero(label,*values):
    for val in values:
        if m.cancel(m.together(val))!=0: raise ValueError(label,m.factor(val))
    print(label,len(values),'exact zeros',flush=True)
# Solve for the latitude polynomial by projecting onto u monomials, before
# specifying the normalizing constant or using any TS coefficients.
s=1-u**2
def system(k):
    return m.Matrix([[(1+x)*k/2,(c-l+x*k*u)/x],[(c+l+x*k*u)/s,4*u/s-(1+x)*k/2]])
v=m.symbols('v0:8')
f=sum(v[j]*u**j for j in range(4))
R=m.Matrix([[f,s*(v[4]+v[5]*u*u)],[v[6]+v[7]*u*u,f.subs(u,-u)]])
def defect(M): return M.diff(u)+M*system(k)-system(-k)*M
eq=[b for a0 in defect(R) for b in m.Poly(m.cancel(2*x*s*a0),u).all_coeffs() if b!=0]
D=m.linear_eq_to_matrix(eq,v)[0]
K=DomainMatrix.from_Matrix(D).nullspace().to_Matrix()
if K.shape!=(1,8): raise ArithmeticError(K.shape)
# Normalize by evaluating the cubic jet at u=0 on input (1,0).
h=(1+x)*k/2
A=c-l; B=c+l
p2=h*h+A*B/x
v2=x*k
p3=h*p2+2*k*B+A*v2/x
d=k*(1-x)/2
j0=x*x*(p3-6*h+3*d*(p2-2)+3*d*d*h+d**3)
co=[m.cancel(j0*b/K[6]) for b in K]
print('rank 7. recovered a0..3, h0,h2,j0,j2',*[m.factor(b) for b in co],sep='\n',flush=True)
Y=R.subs(dict(zip(v,co)))
zero('transport',*defect(Y))
F=(l-c)*(l*l-c*c+2*x)+k*k*x*x*(1+c-2*x-l)
g=l*l-x*x*k*k+(1-2*x)*l+3*x-m.Rational(15,4)
G=x*k*g
J=k**3*x*x*(1-x)**2
zero('entry comparison',co[0]-F+J*(l-c)/(x*k),co[1]-G+J,co[2]-J*(l-c)/(x*k),co[3]-J,
     co[4]-k*((1-2*x)*l*l+(4*x-3)*l-c*x+c*c)-k**3*x**4,co[5]+J,
     co[6]-k*((x*x-2*x)*l*l+x*x*l-15*x*x/4+9*x/2)-k**3*x*x,co[7]+J)
# Independent physical variables for N, and raw-series limits without F or G.
b=2*q/(1-q*q); C=c/q
def raw(lam,tau):
    X=lam**2-tau**2
    g=1/q-2*q
    return (lam-C)**2*(X-C*C+2)**2-tau**2*(X*X-(2*C*C-g*g)*X-g*(3/q**2-2)*lam+
                                            117/(16*q**4)-3/q**2-3)
zero('composition and elimination',*(Y.subs(k,-k)*Y-m.eye(2)*(F**2-G**2)),
     F+(1+c-2*x-l)*g-2*(2*l-3)*(x-1)**2,(F**2-G**2).subs(x,q*q)-q**6*raw(l/q,q*k))
# Binomial expansion through q^10, sufficient even before cancellation.
root=sum(m.binomial(m.S.Half,i)*(q*q*E/c**2)**i for i in range(6))
def lowest(p,n):
    num,den=m.fraction(m.cancel(p/q**n))
    if den.subs(q,0)==0: raise ArithmeticError('uncanceled denominator')
    return m.cancel(num.subs(q,0)/den.subs(q,0))
grav=lowest(72*(2*q*q*w*w+raw(C*root,b*z)/8),2)
em=lowest(raw(-C*root,b*z)/9,-2)
print('spin2',grav,'spin1',em,flush=True)
zero('Kerr',grav-(E**2*(E+2)**2+8*z*z*E*(6-5*E)+144*(z**4+w**2)),em-(E+2)**2+4*z*z)
# Extract i*omega coefficient from a formal reciprocal-frequency expansion.
S=r*r+a*a; Delta=S-2*r+q*q; beta=q*b; H=S+beta*Delta
nu=m.Symbol('nu',real=True)
dr=lambda y:m.diff(y,r)
# At w=1/t, P=P1/t+P0+O(t). Use the two conjugate symbols.
def Laurent(i):
    P1=-2*i*H/Delta
    P0=2*dr(Delta)/Delta-b/(b*(r-q*q)-i*nu)
    return -2*i*b*(r-q*q)*C/Delta-(P1*P0+dr(P1))/2
skew=m.cancel((Laurent(m.I)-Laurent(-m.I))/(2*m.I))
skew=m.cancel(skew.subs(nu**2,a*a*b*b+S*S/Delta))
cubic=2*r*Delta-(r-1)*S
zero('turning factor',skew*Delta**2*H+cubic*(2*S+3*beta*Delta))
# Verify raw radial concomitant as a matrix identity and its infinity powers.
def phys(e):
    return m.Matrix([[0,-e*b*w*(r-q*q)+m.I*(C+e*l)],
                     [(-e*b*w*(r-q*q)+m.I*(C-e*l))/Delta,
                      ((3*e-1)*dr(Delta)/2+2*m.I*w*H)/Delta]])
P=m.Matrix([[1,1],[m.I*q,m.I/q]])
W=m.diag(1,Delta)
zero('sesquilinear flux',*(phys(-1).T*W+dr(W)+W*phys(1).xreplace({m.I:-m.I})))
for e in [-1,1]:
    U=m.diag(1,r)
    L=(dr(U)+U*phys(e))*U.inv()
    V=P if e==-1 else P.xreplace({m.I:-m.I})
    # i/Q is represented as I/q. For positive sign both columns reverse.
    # Extract the first two powers before conjugating, to avoid large rational expansions.
    def first_two(y):
        num,den=m.fraction(m.cancel(y.subs(r,1/t)))
        x0=num.subs(t,0)/den.subs(t,0)
        x1=(num.diff(t).subs(t,0)-x0*den.diff(t).subs(t,0))/den.subs(t,0)
        return x0,x1
    M0=V.inv()*L.applyfunc(lambda y:first_two(y)[0])*V
    M1=V.inv()*L.applyfunc(lambda y:first_two(y)[1])*V
    M1=M1.applyfunc(m.cancel)
    zero('phases '+str(e),*(M0-m.I*w*m.diag(beta,beta+2)),M1[0,0]-3*e,M1[1,1]-4*m.I*w)
    print('powers',e,M1[0,0],M1[1,1])
# Reconstruct the multiplier of the transformed conserved current.
y=t+2
J=t*y**4/(y+beta)
zero('Abel current',m.diff(J,t)/J-1/t-4/y+1/(y+beta),(J/t).subs(t,0)-8*(1-q*q))
# Kubota, Kyutoku & Motohashi, arXiv:2612.23784, (4) and (S4)-(S8).
# x here is charge squared. Their x and y both equal X0 for m=0.
Lhat=3*(l-c)/x
mu=(l*l-c*c)/x
Ls=2*l/3
X0=k*k/4
K4=(Lhat**2*(mu+2)**2+144*w*w-
    m.Rational(4,3)*Lhat*(36+30*Lhat+12*x*Lhat+12*x*Lhat**2+x**2*Lhat**3)*X0+
    16*Lhat*(1-x)*(6+x*Lhat)*X0+48*(3+6*x*Lhat+x*x*Lhat**2)*X0**2-
    576*x*(1-x)*X0**2-576*x*x*X0**3)
zero('KKM separation',Ls**2-1-4*x*mu/9,Lhat*(1+x*Lhat/9)-mu)
W=m.I*w
fplus=(1+Ls)/2+2*W*x*(r-x)/(3*(1-x))
gplus=Lhat-6*W*(r-x)/(1-x)
zero('KKM radial coefficients',3*fplus-(c+l+2*W*x*(r-x)/(1-x)),
     -x*gplus/3-(c-l+2*W*x*(r-x)/(1-x)))
zero('KKM Eq.4 minus 72 c_rad / x',K4-144*w*w-9*(F*F-G*G)/x**4)
print('PASS')
