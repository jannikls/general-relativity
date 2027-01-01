"""Exact rational operations and rational-function algebra only."""
import sympy as S
from fractions import Fraction as R
print("sympy",S.__version__)
def check(label,a,b):
    if not (S.cancel(a-b)==0): raise ValueError(label)
    print("identity",label,S.factor(a))
x,s,b,u,v,t,z,e,d,m,A,J,nu,h,g,l,B=S.symbols('x s b u v t z e d m A J nu h g l B')
K=-(1-x)*(1+2*x)**2/(4*x**3)
D=K-1
check('moment',-((b+2*s)/4)**2/(s**3/(4*(b-s))),K.subs(x,s/b))
check('delta',D,-(1+3*x)/(4*x**3))
check('slope',S.diff(D,x),3*(1+2*x)/(4*x**4))
check('endpoint-slope',S.diff(D,x).subs(x,1),S.Rational(9,4))
check('octupole',-A*J*m**2/J**3,-A*m**2/J**2)
check('circle',2-(1-x)*(1+2*x)**2,(1+x)*(2*x-1)**2)
check('cap-ring', (1+2*x)**2*(1-x)-1,x*(3-4*x**2))
check('edge',D.subs(x,S.Rational(2,3)),-S.Rational(81,32))
check('near_limit',K.subs(x,1-e).series(e,0,3).removeO(),-9*e/4-15*e**2/4)
# Leading PN aligned terms with X+Y=1. Compare Eq. 15 in 2608.07237.
X=x; Y=1-x
cs=(u+v)/2; ca=(u-v)/2
P=50*(2*X*Y-1)*(cs**2+ca**2)-100*(X-Y)*cs*ca
Q=100*(2*X*Y-1)*cs*ca-50*(X-Y)*(cs**2+ca**2)
check('SIQM4',P*d+Q*e,-50*((X*u)**2*(d+e)+(Y*v)**2*(d-e)))
check('PsiQ',3/(128*nu*z**5)*P*z**4,-75*((X*u)**2+(Y*v)**2)/(64*nu*z))
T=-10*h*(3*l+1)/9-5*z**2*h*(952*nu+995)/168+5*z**3*(3*l-1)*(-4*g+h*B)/9
Tr=-10*h*l/3-5*z**2*h*(952*nu+995)/168+5*z**3*l*(-4*g+h*B)/3
check('clock terms',T-Tr,-10*h/9-5*z**3*(-4*g+h*B)/9)
check('25PNlinear',-10*h/9,S.Rational(25,4)*(-8*h/45))
check('4PNstatic',T.subs({h:0,g:2*(X**4+Y**4)}),S.Rational(25,2)*S.Rational(16,45)*(X**4+Y**4)*z**3*(1-3*l))
check('cap',T.subs({h:0,g:0}),0)
check('heating',S.Rational(16,15)*2/6,S.Rational(16,45))
# Two-center H=(V,K,L,U), in the units of the midpoint note.
V,k,L,U=S.symbols('V k L U')
H=(V,k,L,U)
a=(1,1,-1,S.Rational(1,2))
c=(-1,1,1,S.Rational(1,2))
bg=(1,t,S.Rational(1,3),-t/2-t**3)
def pair(a,c):
    return a[0]*c[3]-a[3]*c[0]+S.Rational(3,2)*(a[1]*c[2]-a[2]*c[1])
check('DSZ',pair(a,c),4)
check('integrability',pair(a,bg)+pair(c,bg),0)
r=-pair(a,c)/pair(a,bg)
check('d',r,4/(t*(t**2-1)))
q=(L+k**2/V)**3*V-(U+3*k*L/(2*V)+k**3/V**2)**2*V**2
q=S.cancel(q)
check('quartic',q,V*L**3+3*k**2*L**2/4-3*k*L*U*V-2*k**3*U-U**2*V**2)
I=q.subs(dict(zip(H,bg)))
check('I(h)',I,(3*t*t+1)**3/27)
def mass(a):
    return S.factor(sum(q.diff(y)*val for y,val in zip(H,a)).subs(dict(zip(H,bg)))/(4*I))
ma,mb=mass(a),mass(c)
M=S.factor(ma+mb)
eps=S.factor((ma-mb)/M)
check('M',M,9*t/(3*t**2+1))
check('dipole_fraction',eps,-(3*t**2+4)/(9*t))
check('d/M',r/M,4*(3*t*t+1)/(9*t*t*(t*t-1)))
cm=eps*r/2
m2=ma*(r/2-cm)**2+mb*(-r/2-cm)**2
check('M2central',m2,M*r**2*(1-eps**2)/4)
j=(pair(a,bg)-pair(c,bg))*r/4
check('J2',j**2,4)
app=S.factor(-I*M*m2/j**2)
print('apparent centered K',app,'chi^2',S.factor(j**2/(I*M**4)))
shift=S.solve(S.diff((d+u*e)*(1+e*(d+u*e)**2/4),e).subs(e,0),u)[0]
check('shift',shift,-d**3/4)
check('midpoint',m*d*shift/2/(2*m**5),-(d/m)**4/16)
print('t=2',[(label,S.factor(val.subs(t,2))) for label,val in [
    ('ma',ma),('mb',mb),('d/M',r/M),('mid_k2',-(r/M)**4/16),('central_factor',1-eps**2),
    ('K_app',app),('chi2',j**2/(I*M**4)),('M2/M^3',m2/M**3)]])
if not (app.subs(t,2)<0 and app.subs(t,3)>0): raise ValueError('src/exact.py verification failed at original line 72')
# Cubic inverse by bisection and independent integer sign check.
for T in map(R,['500','32.7','2.4','28','2','85','3','27.3','1.9','85.1','3.1','5','4.5','2.45']):
    a=R(0); b=R(1)
    for _ in range(120):
        mid=(a+b)/2
        if 4*T*mid**3<1+3*mid:a=mid
        else:b=mid
    def poly(r):return 4*T.numerator*r.numerator**3-T.denominator*(r.denominator+3*r.numerator)*r.denominator**2
    if not (poly(a)<0<=poly(b)): raise ValueError('src/exact.py verification failed at original line 81')
    print('inverse',T,a,b,float(b))
for i in range(1,1024):
    x=R(i,1024)
    d=-(1-x)*(1+2*x)**2/(4*x**3)-1
    if not (d==-(1+3*x)/(4*x**3)<-1): raise ValueError('src/exact.py verification failed at original line 86')
    if i>1:
        if not (last<d): raise ValueError('src/exact.py verification failed at original line 87')
    last=d
print('PASS 1023 rational points')
