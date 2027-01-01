"""Independent check of the characteristic formula and one-sided lower bound."""
import sympy as s
import platform
print("trace",s.__version__)
x,t,y,p,B,a=s.symbols('x t y p B a',positive=True)
def zero(n,e):
    if s.cancel(s.expand(e)) != 0: raise ArithmeticError(n)
    print('PASS',n)
F=s.Function('F')(t,x)
d=lambda g,n=1:s.diff(g,x,n)
T=lambda g:2*s.diff(g,t)+x*x*d(g)+6*x*g
L=2*s.diff(d(F),t)+x*x*d(F,2)-2*x*d(F)-4*F
zero('L2 differentiated four times',d(L,4)-T(d(F,5)))
zero('lower twice',d(L,2)-(2*s.diff(d(F,3),t)+x*x*d(F,4)+2*x*d(F,3)-6*d(F,2)))
z=1+x*t/2
zero('transport',T(s.Function('g')(x/z)/z**6))
R=y/(1-y*t/2)
zero('moment Jacobian',R**4*(1+R*t/2)**(-6)*s.diff(R,y)-y**4)
zero('telescoping',d(sum((-x)**k*d(F,k)/s.factorial(k) for k in range(5)))-x**4*d(F,5)/24)
zero('constant charge moment',-s.integrate(y**4,(y,0,2/t))/24+4/(15*t**5))
K=y**3*(1-y*t/2)/12
zero('integrated shear kernel',s.integrate(K,(y,0,2/t))-1/(15*t**4))
zero('first moment',s.integrate(y*K,(y,0,2/t))-4/(45*t**5))
zero('translated family from initial data',s.integrate(y**4/(1+a*y/2)**6,(y,0,2/t))/24-4/(15*(a+t)**5))
I=s.integrate((p-4*B/(3*t))**2/(57600*t**8),(t,4*B/p,s.oo))
c=s.cancel(I*B**7/p**9)
print('pi*c_transport',c,'relative to published-in-note constant',c*158544691200)
zero('direct lower',c-s.Rational(163,2268*57600*4**7))
if not c>1/s.Integer(26424115200)>1/s.Integer(158544691200): raise ArithmeticError("gain")
print('ALL TRANSPORT PASS')
