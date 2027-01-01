"""Fresh symbolic checks. No external files or floating point input."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import sympy as s
from sympy import symbols, expand, cancel, diff, factor, Rational as R
print("SymPy",s.__version__)
def check(label,z):
    assert cancel(z)==0,(label,factor(z))
    print("identity",label,"PASS")
def atzero(z,n):
    return s.series(z,t,0,n+1).removeO().expand().coeff(t,n)

t,M,J,P,T,H,k,S,Q,ct,c,a,u,r,x,e=symbols('t M J P T H k S Q ct c a u r x e')
# t = inverse radial distance. phi azimuth, z an internal direction.
d=symbols('d') # sine squared
g=s.Matrix([[-1+ct*t,-2*J*d*t,P*t],[-2*J*d*t,d/t**2,0],[P*t,0,1+T*t]])
gi=g.inv()
for i,target in enumerate((ct,-6*J*d,P)):
    raised=sum(gi[0,j]*(-t**2)*diff(g[j,i],t) for j in range(3))
    check('raised F^rt '+str(i),atzero(raised,2)-target)
check('axial surface coefficient',s.integrate(6*J*(1-x**2),(x,-1,1))*2*s.pi-16*s.pi*J)
check('Einstein frame',atzero(s.sqrt(1+T*t)*(-1+ct*t-P**2*t**2/(1+T*t)),1)-ct+T/2)
check('Frobenius excess',((2*H+T**2)/(16*M**2)-1-2/k-(H-T**2/k)/(8*M**2)).subs(T,-4*M))
# Stationary phase at first order from v^-9 dt/dv and v^3 frequency.
z,B=symbols('z B')
F=(1-z**3)*z**-9
check('minus one PN conversion',s.integrate(-B*z**-2*F,(z,1,s.oo))/s.integrate(F,(z,1,s.oo))+4*B/7)
print('GW threshold ratio',R(5,168)*12500,'circle',R(5,56)*12500)
# Exact centered rod far field and radial shift in ACMC coordinates.
K,sig=symbols('K sig')
leg=(3*x**2-1)/2
Rpm=lambda sign:s.sqrt(1+sig**2*t**2+sign*2*sig*x*t)
D=Rpm(1)+Rpm(-1)
U=M/(2*sig)*s.log((D-2*sig*t)/(D+2*sig*t))
check('rod monopole',atzero(U,1)+M)
check('rod quadrupole before coordinate correction',atzero(U,3)+M*sig**2*leg/3)
U3=-M*t-M*K*(1-x**2)*t**3/2-M*sig**2*leg*t**3/3
mon=-1-2*U3-2*U3**2-R(4,3)*U3**3
check('ACMC Legendre projection',R(5,2)*s.integrate(atzero(mon,3)*leg,(x,-1,1))-2*M*(sig**2-K)/3)
check('chain tradeoff', (3*(sig**2-K)/(3*M**2)+1+2*S-3).subs({sig:2*M,K:2*M**2*(1+S)}))
# Direct computation of Ric_rr for the Kerr-type orbit metric
# in (r, x=cos theta, phi), via Christoffel symbols.
D=r**2-c**2
E=D+a**2*(1-x**2)
G=[E/D,E/(1-x**2),D*(1-x**2)]
co=[r,x,s.Symbol('phi')]
def gamma(i,j,l):
    return ((diff(G[i],co[l]) if i==j else 0)+(diff(G[i],co[j]) if i==l else 0)
             -(diff(G[j],co[i]) if j==l else 0))/(2*G[i])
I=range(3)
Ric=sum(diff(gamma(i,0,0),co[i])-diff(gamma(i,i,0),r)+sum(
    gamma(i,j,i)*gamma(j,0,0)-gamma(i,j,0)*gamma(j,i,0) for j in I) for i in I)
Ric=factor(Ric)
print('Ric_rr =',Ric)
check('Kerr base r^-4',atzero(Ric.subs(r,1/t),4)-2*(c**2-a**2))
check('cone slope squared',cancel((G[2]/(4*G[0]*e**2)).subs(r,c+e)).subs(e,0)-c**2/a**2)
p=s.Symbol('p')
check('winding excess', (M**2+S-(1-p**2)*c**2)-(M**2+S+3*c**2)-(p**2-4)*c**2)
check('topological stars',((2*r+x)/4)**2+3*x**2/16-3*r*x/4-((x-r)/2)**2)
# Euclidean Schwarzschild orthonormal diagonal components, r0=1.
f=1-1/r
v=s.Function('v')(r)
b=cancel(-diff(r*(r-1)*v,r)/(3-2*r))
A=-v-2*b
def lap(h):
    return -f*diff(h,r,2)-(2*f/r+diff(f,r))*diff(h,r)
spin01=diff(f,r)**2/(2*f)
tt=lap(A)+spin01*(A-v)-2*(v-b)/r**3
rr=lap(v)+spin01*(v-A)+4*f*(v-b)/r**2-2*(A-b)/r**3
ang=lap(b)+2*f*(b-v)/r**2+(A+v-2*b)/r**3
check('transverse',diff(v,r)+diff(f,r)/(2*f)*(v-A)+2*(v-b)/r)
check('operator trace',tt+rr+2*ang)
F=r*(r-1)*(2*r-3)
G=8*r*r-22*r+12
ode=F*diff(v,r,2)+G*diff(v,r)-(8+u*r*r*(2*r-3))*v
check('radial tensor equation',(rr+u*v)*(-r**2*(2*r-3))-ode)
sol=(-(G)*diff(v,r)+(8+u*r*r*(2*r-3))*v)/F
def reduce_ode(q):
    return q.subs(diff(v,r,3),diff(sol,r)).subs(diff(v,r,2),sol)
check('remaining component',reduce_ode(ang+u*b))
Y=cancel((4*r-4)*A-2*b)
P=r*(r-1); d=4*r-3
def master(y,lam):
    return P*d*diff(y,r,2)+(3-2*r)*diff(y,r)+(2-lam*r*r*d)*y
check('TT to regular equation',reduce_ode(master(Y,u)))
L=s.Matrix([Y,reduce_ode(diff(Y,r))]).jacobian([v,diff(v,r)])
check('map determinant',L.det()+4*r**3*u*(r-1)*d**2/(2*r-3)**2)
inv=L.inv().applyfunc(factor)
print('inverse map first row:',inv[0,0],inv[0,1])
w=s.Function('w')(r)
check('pulsation transform',master(d*w,u)-d**2*(diff(P*diff(w,r),r)+(6/d**2-u*r**2)*w))
check('one-node zero solution',master(3-2*r,0))
# Quadratic form in t=1/r: radial kinetic + frame rotation + curvature.
def density(vt):
    ft=1-t
    bt=cancel(t**3*diff(ft*vt/t**2,t)/(3*t-2))
    at=-vt-2*bt
    assert at.subs(t,1)==vt.subs(t,1)
    H=ft*(diff(at,t)**2+diff(vt,t)**2+2*diff(bt,t)**2)+(at-vt)**2/(2*ft)+4*ft*(vt-bt)**2/t**2-4*(at-bt)*(vt-bt)/t
    N=(at**2+vt**2+2*bt**2)/t**4
    h0=[cancel(q.subs(v,vt.subs(t,1/r)).doit()) for q in (tt,rr,ang)]
    direct=(at*h0[0].subs(r,1/t)+vt*h0[1].subs(r,1/t)+2*bt*h0[2].subs(r,1/t))/t**4
    def integ(poly):
        return sum(C/(n+1) for (n,),C in s.Poly(cancel(poly),t).terms())
    print('a,v,b =',*[factor(q) for q in [at,vt,bt]])
    print('H density',cancel(H),'N density',cancel(N))
    h,n=integ(H),integ(N)
    assert h==integ(direct)
    print('H',h,'N',n,'RQ',h/n,'growth floor',s.N(s.sqrt(-h/n)/4,50))
    return h,n
assert density(t**4)==(-R(4,7),R(4,5))
trial=t**4*(1000+(2-3*t)**2*(-521+793*t-355*t**2))
h,n=density(trial)
assert (h,n)==(-R(10355741012,15015),R(13492256842,15015))
assert -h>16*n*R(219022,10**6)**2
print('ALL EXACT CHECKS PASS')
