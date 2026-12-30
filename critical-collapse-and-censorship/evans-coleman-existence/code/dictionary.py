"""Rational identities only. The analytic domain and inequalities are separate checks."""
import os
os.environ['SYMPY_GROUND_TYPES']='python'
import sympy as S
assert __debug__
x,a,n,l,s,u,Z,y,L=S.symbols('x a n l s u Z y L')
q=S.Rational(1,3)
d=1-a
v=x*a
w=1-x*v
b=x*d/w
def check(*args):
    for e in args:assert S.cancel(e)==0,S.factor(e)
G=S.Matrix([[-1,-x],[-x,1-x*x]])
J=S.Matrix([[-1,-v/w],[-1,1/(x*d)]])
H=S.simplify(J*G*J.T)
check(H[0,1],H[0,0]+(1-v*v)/w**2,H[1,1]-(1-v*v)/(x*d)**2)
check((b+v)/(1+b*v)-x,2*(J[1,1]-J[0,1])*x*d/(2*l)-(1-v*v)/(l*w))
e0,e1=J*S.Matrix([1,x]),J[:,1]
check(e0[1]-a/d,e1[1]-1/(x*d),e1[0]-v*e0[0],e0[0]+1/w)
check((1-v*v)/(l*w)-1-((1-l)/l+q*a*3*x*x*d/(w*l)))
print('PASS polar inverse metric, Lorentz boost, velocity addition, frame, logarithmic derivative')
t=3*x*x
h=3*d*((3+a)/2-(t-1)*n)/4
H=(1+q*a)/d
m=t*n-2*(1+q*a)/(1+q)
ll=d+m-q*t*n
check(ll-(2*t*n/3-(1+3*a)/2),h.subs({x:0,a:-1})/2-3*(1+n)/4)
# At fixed Y, (Q Psi)' = -P Psi. These are formal first-jet identities.
D,D1,D2,P,f,f1,w1,w1x,w1xx,psi=S.symbols('D D1 D2 P f f1 w1 w1x w1xx psi')
Qw1=D1*w1-P*psi
Qw1x=D2*w1+2*D1*w1x-P*f*psi-P*w1
Qw2=Qw1x+D*f1*w1-f*Qw1
P1=P-D2-D1*f-D*f1
check(Qw2-2*D1*(w1x-f*w1)+P1*w1)
eps,p,sigma,V,T=S.symbols('eps p sigma V T')
logw=-p-2*f-eps/x
check(logw+p+2*f+eps/x, -D*logw-D1+2*(2*D1+1-sigma)-(2-2*sigma+3*D1+D*(p+2*f+eps/x)))
print('PASS central density, background speed, odd wave commutation and current signs')
# For the translation branch, n(x)-n_c=O(x^2) is irrelevant at these orders.
a0=-1+4*n*x**2/5
def series(p,k):return S.series(p,x,0,k).removeO().expand()
A=series((ll/d).subs(a,a0),4)
inv=series((1/d).subs(a,a0),4)
chi=1/x+u*x
chi_z=A*chi.diff(x)
Ds=s*chi+x*chi_z
T=chi_z-x*Ds
eq=series(-(s-2)*Ds+A*T.diff(x)+2*inv*T/x,0)
check(eq.coeff(x,-3))
u0=S.solve(eq.coeff(x,-1),u)[0]
R2=series((x**2*d**2/(1+x*x*(2*h*H-a*a))).subs(a,a0),6)
trace=series(-chi+R2*inv*(a0*Ds-chi_z/x),2).subs(u,u0).expand()
density=series(R2*inv*(-(m.subs(a,a0)+2*a0)*Ds+3*x*n*chi_z),2)
check(trace+x*(n+(2*s-1)**2),density-x*(6*(s-S.Rational(1,2))-3*n))
print('PASS regular dipole translation, trace and density jets, derivative 4(2s-1)')
