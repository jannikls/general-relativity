"""Kerr perturbation calculation up to the exact two-sided system."""
import sympy as s
from math import comb
from itertools import product
L,Z,X,a,b,f,A,B,C,D,g,j=s.symbols('L Z X a b f A B C D g j')
t0=(a*L+A*L**2,1+f*L+g*L**2,b*L+B*L**2)
t1=(-a*L+C*L**2,1-f*L+j*L**2,-b*L+D*L**2)
pol=lambda t:t[0]+2*t[1]*Z+t[2]*Z**2
poly=(pol(t0)*pol(t1)).expand()
odd=[poly.coeff(Z,i).coeff(L,2) for i in [1,3]]
sol=s.solve(odd,[A,B])
assert s.expand((A+C).subs(sol)-2*a*f)==0 and s.expand((B+D).subs(sol)-2*b*f)==0
assert poly.coeff(Z,2).coeff(L,0)==4
for d,r in [(0,a),(4,b)]:
 assert s.expand(poly.coeff(Z,d).coeff(L,2)*6*X/4+3*X*r*r/2)==0
print('quartic to second order',sol,'background scale 3X/2, extremes -3X(a^2,b^2)/2')
r,t,l,n,rb,lb,u,v,w,z,pa,ea,pb,eb=s.symbols('r t l n rb lb u v w z pa ea pb eb')
# Connection shifts in the normalized Maxwell equations.
for k,q,d,first,other in [(l,a,u,u-l*a,w),(n,a,v,v-n*a,z),(r,b,w,w-r*b,u),(t,b,z,z-t*b,v)]:
 assert s.expand(first*f+q*other+k*q*f-d*f-q*other)==0
# Extreme Bianchi, and Ricci off-diagonal curvature with additive connection.
for k,d in [(l,u),(n,v)]:
 psi=-3*X*a**2/2
 assert s.cancel((3*k*psi+psi.diff(a)*(d-k*a)-k*psi)/(3*X)+a*d)==0
kap,sig=s.symbols('kap sig')
# B_01 from torsion. Dotted offdiagonal entries conjugate to the swapped direction.
G=[(kap,l),(sig,n),(r,0),(t,0)]
H=[(s.Symbol('kb'),lb),(rb,s.Symbol('sbP'))]
def slot(i,j,d):
 if j^d==2:return G[i][j//2]
 if j^d==1:return H[i][j%2]
 return 0
tors=[slot(0,1,d)-slot(1,0,d) for d in range(4)]
assert tors==[lb,-rb,-sig,kap]
torsion=sum(x*y[0] for x,y in zip(tors,G))
br_f=rb*v-lb*u
ricci=(-pa*v+ea*u-a*br_f+torsion.subs({kap:-a*u,sig:-a*v})+3*X*a*a/2)
assert not s.expand(ricci+(v*(pa-r*a)-u*(ea-t*a)-3*X*a*a/2))
# [p,e]b with q=0 and background pt-er=r*(t-lb)-t*(r-rb)
mixed=rb*(z-t*b)-lb*(w-r*b)+(r*(t-lb)-t*(r-rb))*b+t*(w-r*b)-r*(z-t*b)
assert not s.expand(mixed-((rb-r)*z+(t-lb)*w))
curl=pa*z-ea*w+a*mixed-rb*a*z+lb*a*w
assert not s.expand(curl-z*(pa-r*a)+w*(ea-t*a))
print('mean gradient, extreme Bianchi, Ricci and curl',tors,s.factor(ricci),s.factor(curl))
det=u*z-v*w
h=3*X*a*b/(2*det)
for x,y,c,d,e,m in [(u,v,w,z,a,b),(z,w,v,u,b,a)]:
 res=s.solve([y*A-x*B-3*X*e**2/2,d*A-c*B],[A,B])
 assert not s.cancel(res[A]+h*e*c/m) and not s.cancel(res[B]+h*e*d/m)
print('direct and primed Cramer laws agree')
