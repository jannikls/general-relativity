"""Independent exact reduction using logarithmic derivatives, no jet code."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as S
print("SymPy",S.__version__)
def check(label,v):
    y=S.factor(v)
    print(label, y,flush=True)
    assert y==0
x,c,D,Q,A,w,m,l,d,C,k,z=S.symbols('x c D Q A w m l d C k z', positive=True)
y=x+2
T=D*x+2
q=1-D
kap=D*k
a2=D*(1-k)
R=kap*x*x+2*(1+D)*x+4
F=y**3/x-q*y**2-a2*(x+2/D)*(x-2*q/D)
phi=F-a2*4*q/D**2
check('F shift',phi-y*R/x)
p=(2*D**2*x**3+7*D*x**2+(3-D)**2*x-4*D)/(y*T**2)
def L(f): return x*S.diff(f,x)
for sign in [1,-1]:
    W=D/T/y**(3*sign)
    P=x*y*W
    check('speed squared',W*phi/P-R/x**2)
    u=S.cancel(L(W)/(2*W))
    check('p spin '+str(sign),S.cancel(y/x*(L(u)+u**2+x/y*u)+sign*3/T-p))
check('shifted potential',(l**2-C**2-2*Q*l/T)-((l-d/2)**2-(C+d/2)**2+
    2+(l-d/2)*(d-2*Q/T)-d*Q/T)-(d*d+2*C*d-4)/2)
e=S.symbols('e')
check('coupling',(e-2/T-D*(2*e**2/(e+4)+e*x)/T)-2*(q*e**2+3*e-4)/((e+4)*T))
# Derive the trigonometric primitive directly from the P,R coefficients.
s,h,t,b,ell,U,V,P1,Rprime=S.symbols('s h t b ell U V P1 Rprime')
H=2*C+d+2*z*b*c
left=(-H*U/2-Rprime-4*t*V+z*ell*s*V)**2+(P1+z*ell*s*U+(H/2-d)*V)**2
right=(P1-d*V)**2-z*(2+h)*s*(P1-d*V)*U/2+Rprime**2-z*(4-h)*s*Rprime*V/3+z*z*(b*b+s*s)*(U*U+V*V)
ex=S.expand(left-right-(C+d/2)**2*(U*U+V*V))
gU,gV=[S.diff(ex,r) for r in [P1,Rprime]]
check('primitive integrability',S.diff(gU,V)-S.diff(gV,U))
primitive=S.expand((U*gU+V*gV)/2)
print('primitive',S.collect(primitive,[U,V]))
dot=S.diff(primitive,s)*c-S.diff(primitive,c)*s-S.diff(primitive,t)*(1+t*t)+gU*(P1+3*t*U/2)+gV*(Rprime+5*t*V/2)
res=S.expand(ex-dot)
check('angular polynomial',(res-(
 V**2*(4-d*d-2*C*d)+z*c*(U*U+V*V)*(2*C*b-3*(ell+1))+
 z*c*(U*U-V*V)*(b*d-ell+1-h)+z*s*U*V/2*(4*b-d*(2+h+4*ell))+
 8*z*ell*V*V*(c-s*t)+z*z*(U*U+V*V)*(s*s*(ell**2-1-b*b)+b*b*(c*c+s*s-1)))).subs(c,s*t))
# Divisibility at x0 with D eliminated by its cubic, kappa kept independent.
K=S.symbols('K')
R0=K*x*x+2*(4/c**2-K*(c+1))*x+4
check('theta factor',(L(R0)/R0-2/y)-(x-c)*(2*K*x**2+8*(x+c)/c**2)/(y*R0))
# Corner limits use the exact differentiated formula, scaled by R^(3/2).
def current(rho,U,G,f,p,T):
    n=U/2+rho/4
    pot=S.cancel(L(n)+n*n-rho*n/2+U*(2-1/T+p))
    def op(v): return S.cancel(f*((rho+L(G))*v-L(v)))
    j=S.cancel(L(f)+f*L(G))
    h=S.cancel(L(j)-rho*j/2)
    return op,S.factor(op(pot)+(rho*h-L(h))/2)
Z=(x-2)/y
f=Z*(1+2*Z/5)
op,g0=current(x/y,x/y,S.Integer(0),f,9*x/(4*y),2*S.Integer(1))
check('inner g0',g0-x*(441*x**4-2124*x**3+4668*x*x-1008*x+1472)/(80*y**5))
check('inner theta',op(x/y)-x*(x-2)**2*(7*x+6)/(5*y**4))
glin=op(x/y*(x+S.Rational(2,5))/2)
mu=f*Z*(2*y)*x*(x+6)/y/16
bound=S.factor(g0-glin**2/(4*mu))
check('inner frequency loss',bound-3*x*(3675*x**5+4350*x**4-73348*x**3+217128*x*x-40736*x+73344)/(2000*y**5*(x+6)))
# Here x denotes X.
G=(1-k)/y
f=S.Rational(7,5)*(1+(1-k)/2-G)
rho=(2*k*x+2)/(k*x+2)
op,g0=current(rho,S.Integer(1),G,f,(2*x*x+7*x+9)/y**2,y)
g1=S.factor(op(x/y))
alpha=op(S.Integer(1))
gamma=f*x*x*(k*x+2)/(4*y**2)
print('outer g1',g1)
print('outer 4gamma-g1',S.factor(4*gamma-g1))
print('outer 4alpha-g1',S.factor(4*alpha-g1))
num,den=S.fraction(S.factor(g0-2*g1))
print('outer denominator',den)
print('outer numerator',S.collect(S.expand(num),x))
# Bernstein substitution k=v/(1+v) suffices for coefficient positivity.
v=S.symbols('v')
for label,fn in [('g1',g1),('alpha regime',4*alpha-g1),('gamma regime',4*gamma-g1),('endpoint',g0-2*g1)]:
    nu,de=S.fraction(S.cancel(fn.subs(k,v/(1+v))))
    for pol in [nu,de]:
        coeff=S.Poly(pol,x,v).coeffs()
        assert min(coeff)>0
    print(label,'nonnegative coefficients in X,v. k=1 limit',S.factor(fn.subs(k,1)))
print('PASS')
