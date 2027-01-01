"""Exact geometric first law, critical reduction, RN response and literature test."""
import sympy as S
from common import finish,check
r,a,q,p,t,x,y,s,c,k,z,f,b,j,U=S.symbols('r a q p t x y s c k z f b j U')
Q=S.Rational
X=1-a*a*p
H=r*r+a*a
m=(H*(1+p*r*r)+q*q)/(2*r)
M=m/X**2
A=H/X
T=(3*p*r**4+(1+p*a*a)*r*r-a*a-q*q)/(4*r*H) # pi*T
pot=q*r/H
omega=a*(1+p*r*r)/H
charge=q/X
J=a*M
def g(A,p,u,j):return (A+u+p*A**2)**2/A+j**2*(1/A+p)
G=g(t,p,U,j)
subs={t:A,U:charge**2,j:2*J}
Vp=G.diff(p).subs(subs)/(8*M)
check('enthalpy',G.subs(subs)-4*M**2)
check('angular ratio',(j**2/(t+U+p*t**2)**2).subs(subs)-a**2/r**2)
for v in [r,a,q,p]:
    check('first law '+str(v),M.diff(v)-T*A.diff(v)-pot*charge.diff(v)-omega*J.diff(v)-(Vp if v==p else 0))
check('Smarr',M-2*T*A-2*omega*J-pot*charge+2*p*Vp)
check('action',M-T*A-omega*J-pot*charge-((1-r*r*p)*H**2-q*q*(r*r-a*a))/(4*r*H*X))
check('shape as pressure derivative',(m-p*r*H)/X-(M-2*p*Vp))
check('charge kernel squared',((q**4/X/r**5)**2-charge**8/A**5*(1+a*a/r**2)**6/(1+(1+p*A)*a*a/r**2)))
# Neutral fixed Omega entropy derivative, Jacobian quotient
neutral={q:0,p:1}
J0=-(M-T*A-omega*J).subs(neutral)/T.subs(neutral)
def jac(F):return F.diff(r)*omega.diff(a).subs(neutral)-F.diff(a)*omega.diff(r).subs(neutral)
check('Kerr entropy',S.factor(jac(T.subs(neutral)*J0))-A.subs(neutral)*S.factor(jac(T.subs(neutral))))
# Grand canonical surface, L=1 and u=a²/r², R=r². k and c terms independently.
u,R=S.symbols('u R')
f=(1-R)/(1-u)
sq=f*R*(1+u)**2
w=1-u*(1+R)**2/(R*(1+u)**2)
def hp(expr):return S.cancel(S.cancel(expr.subs({p:1,q**2:sq,a**2:u*r**2})).subs(r**2,R))
hT=hp(T*r)
check('HP T',hT-(1-f)/(1+u))
check('HP speed',w-(R-u)*(1-R*u)/(R*(1+u)**2))
check('HP k',-hp((m-r*H)*r/X)/(2*hT)+(1-R)/(2*w))
check('HP c',sq**2/(R**2*(1-u*R)*hT)-(1-R)**2*(1+u)**3/(R*(1-u)*w))
# Exact critical locus at t=1, y=4J² and x=Q² in these units
g0=g(t,s,x,S.sqrt(y))
def at(n):return g0.diff(t,n).subs(t,1)
yc=S.solve(at(3),y)[0]
check('critical spin',yc-s*s+x*x)
pol=S.factor((2*at(0)*at(2)-at(1)**2).subs(y,yc))
check('Kerr cubic',pol.subs(x,0)-(1+2*s+2*s*s)*(8*s**3+10*s*s+2*s-1))
check('RN boundary',pol.subs(x,s)-(1+2*s)**3*(6*s-1))
root=(6*s*s+8*s+3-(1+2*s)*S.sqrt(2*(8*s**4+16*s**3+16*s*s+10*s+3)))/(2*s*(3+4*s))
check('physical root',pol.subs(x,root))
# Taylor-coefficient identities, no differentiation along the critical locus.
g1=at(1).subs(y,yc)
check('g1',g1-(1+4*s+2*s*x+2*s*s))
check('quartic',at(4).subs(y,yc)/24-s*s)
# Pressure rescaling generator Hk. Use formal arbitrary M(t,p).
F=S.Function('M')(t,p)
K=p*F/2-p**2*F.diff(p)
for n in (1,2,3):
    check('scheme covariance',K.diff(t,n)+p**2*F.diff(t,n,p)-p*F.diff(t,n)/2)
check('running ratio',p+(K.diff(p)+p*p*F.diff(p,2))/(3*F.diff(p))-p/2-F/(6*F.diff(p)))
# RN units r_c, D=p/p_c, theta=T/T0. Expansion parameter G log/(pi Q²).
D,theta,C=S.symbols('D theta Ctop')
F0=r/2+1/(12*r)+D*r**3/12-theta*r**2/3
F1=k*D/72*(r/2+1/(12*r)-D*r**3/12)-c/(540*r**5)-C*theta/18
crit={D:1,theta:1,r:1}
coords=[D,theta,r]
eq=S.Matrix([F0.diff(r,n) for n in (1,2,3)])
for val in eq:check('classical cusp',val.subs(crit))
matrix=eq.jacobian(coords).subs(crit)
assert matrix.det()!=0
dp,dt,dr=matrix.inv()*(-S.Matrix([F1.diff(r,n).subs(crit) for n in (1,2,3)]))
dv=(F1.diff(D)+sum(delta*F0.diff(D,var) for var,delta in zip(coords,[dp,dt,dr]))).subs(crit)/(3*F0.diff(D).subs(crit))
shifts=list(map(S.factor,[dp,dt,dr,dv,dp+dv-dt,dt-dp/2]))
for got,want in zip(shifts,[(28*c+3*k)/108,(8*c+k)/72,-7*c/27,(5*k-56*c)/216,(k-3*c)/27,-c/54]):
    check('RN response',got-want)
check('absolute R',Q(3,8)*shifts[4].subs(k,0)+c/24)
check('critical C',-18*F1.subs(crit).subs(k,0)-C-c/30)
table={}
for label,cc,kk in [('EM',Q(137,60),Q(89,5)),('EM+3W',Q(283,120),Q(181,10))]:
    for tag,run in [('measured',0),('Planck',kk)]:
        row=[v.subs({c:cc,k:run}) for v in shifts]
        assert row[5]<0 and ((row[4]<0) if run==0 else (row[4]>0))
        table[label+' '+tag]=list(map(str,row))
# Exact coexisting radii of unit L: product z=Q/L, sum b, b²=1-2z.
rr=S.symbols('small')
def rem(expr):
    n,d=S.cancel(expr).as_numer_denom()
    n=S.rem(n,rr**2-b*rr+z,rr)
    check('coexistence ideal',S.rem(n,b*b+2*z-1,b))
mass=r/2*(1+z*z/r**2+r**2)
free=mass-b*r**2
cor=k*(mass-r**3)/2-2*c*z**4/(5*r**5)
def gap(expr):return expr.subs(r,b-rr)-expr.subs(r,rr)
rem(free.diff(r).subs(r,rr))
rem(gap(free))
line=2*c*(1-7*z+11*z*z)/(5*z*(1-2*z))+k*z/(2*(1-2*z))
rem(gap(cor)-b*gap(r**2)*line)
# Magos–Breton v3 eqs 32,33,36,38,39. Q=1. mT=pi*T and P=pi*P.
v,E,Xi,mT=S.symbols('v a_EH X piT')
eos=mT/v-1/(2*v**2)+2/v**4-8*E/v**8
tc=S.solve(eos.diff(v),mT)[0]
pc=eos.subs(mT,tc)
check('36 T',tc-(1-8/v**2+64*E/v**6)/v)
check('36 P',pc-(Q(1,2)-6/v**2+56*E/v**6)/v**2)
cubic=Xi**3-24*Xi**2+448*E
check('33',v**10*eos.diff(v,2).subs(mT,tc)+cubic.subs(Xi,v*v))
dx=-cubic.diff(E)/cubic.diff(Xi).subs(Xi,24)
d2=-cubic.diff(Xi,2).subs(Xi,24)*dx**2/(2*cubic.diff(Xi).subs(Xi,24))
branch=24+dx*E+d2*E**2
def jet(expr):return S.series(expr.subs(v,S.sqrt(branch)),E,0,3).removeO().expand()
temp,press,ratio=map(jet,[tc,pc,pc*v/tc])
check('38 T correct',temp.coeff(E)-1/(432*S.sqrt(6)))
check('38 P printed',press.coeff(E)-Q(7,41472))
check('39 correct',ratio-(Q(3,8)-E/384-23*E**2/82944))
printed=-Q(302,1000000)
factor=ratio.coeff(E)/printed
assert Q(862,100)<factor<Q(863,100)
check('EH map',16*c*ratio.coeff(E)-Q(3,8)*shifts[4].subs(k,0))
finish('thermo',dict(critical_polynomial=str(pol),RN_jacobian=str(matrix),RN_shifts=list(map(str,shifts)),
    order='P,T,r,v,R,TL relative in G log/(pi Q²)',table=table,coexistence=str(line),
    EH=dict(X=str(branch),piT=str(temp),piP=str(press),ratio=str(ratio),linear_printed=str(printed),
            linear_factor=str(factor),quadratic_printed='222/1000000')))
