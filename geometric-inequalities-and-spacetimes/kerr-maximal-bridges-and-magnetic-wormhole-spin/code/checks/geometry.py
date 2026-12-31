"""Independent BL, first variation, power series and extremal certificate."""
import sympy as s
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
def zero(expr):
    assert s.cancel(expr)==0, expr
r,a,x,p,h,u,q=s.symbols('r a x p h u q',real=True)
P=1-x*x
A=r*r+a*a
S=A-a*a*P
de=A-2*r
B=A*A-de*a*a*P
# BL as a sum of squares. Coordinates t,r,x,phi.
co=s.eye(4)
co[0,3]=-a*P
co[3,0]=-a
co[3,3]=A
g=(co.T*s.diag(-de/S,S/de,S/P,P/S)*co).applyfunc(s.cancel)
zero(g.det()+S**2)
E=s.Matrix([[1,0,0],[u,p,0],[0,1,0],[0,0,1]])
zero((E.T*g*E).det()-S*(-de-P*p*p+B*u*u/de))
zero(g[0,0]-g[0,3]**2/g[3,3]+S*de/B)
for b in (s.Rational(-1,2),s.Rational(1,2)):
    dt=-A/de+b
    zero(g[1,1]-S*de*dt**2/B-S*(2*A*b-de*b*b-a*a*P)/B)
    zero(2*a*r*dt/B+a/de - ((a*(A-a*a*P)+2*a*r*b)/B))
print('BL determinant, radial cone and regular azimuth checked')
S=r*r+q*x*x
D=2*r-r*r-q
Q=D-P*p*p
L=s.sqrt(S*Q)
def dx(f): return f.diff(x)+p*f.diff(r)+h*f.diff(p)
K=S/L
EL=s.factor((L.diff(r)-dx(L.diff(p)))/K)
zero(EL-(P*h-2*x*p+P*p*(dx(S)/S-dx(Q)/Q)/2+1-r+r*Q/S))
# extension via level sets r-R(x) with independent r
div=(-D*K).diff(r)+(-P*p*K).diff(x)+h*(-P*p*K).diff(p)
zero(s.factor(div/K)+EL)
z=r-1
Q0=D-p*p
l=s.sqrt(S*Q0)
M=(s.hessian(l,(r,p))*Q0/l).applyfunc(s.factor)
zero(M[1,1]+D/Q0)
zero((M[0,0]-M[1,0]**2/M[1,1])-(Q0*q*x*x/S**2-1+p*p*Q0*r*r/(D*S**2)-2*r*z*Q0/(S*D)-z*z/D))
# sharper identity: two positives = Q/S - (rQ/S)^2 / D
zero((M[0,0]-M[1,0]**2/M[1,1])-(Q0/S-1-(z+r*Q0/S)**2/D))
print('normal divergence, variation and completed-square Schur identity checked')
e,c,b,t,y,v=s.symbols('e c b t y v')
# independent log derivative on sphere t=sin theta, x=cos theta, c=cos y, b=sin y
R=1+e*b
Z=R**2+(1-e*e)*x*x
def dy(f):return c*f.diff(b)-b*f.diff(c)
def dt(f):return x*f.diff(t)-t*f.diff(x)
weight=t*t*c*c*Z
A=dy(weight)/weight/2
J=dt(weight)/weight/2
zero(dy(A)+(c*c+b*b)/c**2+e*b*R/Z+e**2*c**2*(R**2-(1-e*e)*x*x)/Z**2)
zero(dy(J)-dt(A))
zero(dt(A)-2*(1-e*e)*t*x*R*e*c/Z**2)
zero(dt(J)+(t*t+x*x)/t**2+(1-e*e)*(x*x-t*t)/Z+2*((1-e*e)*t*x/Z)**2)
zero(A.diff(e)-c*(R**2+(1-e**2)*x*x*(R+e*b)+2*e**2*R*x*x)/Z**2)
zero(J.diff(e)-2*t*x*R*(e*R+(1-e*e)*b)/Z**2)
print('continuation derivative identities checked')
# Verify the printed coefficients directly with unmultiplied flux.
lines=Path('kerr/tables.md').read_text().split('## Selected')[0].splitlines()
rows=[line.split('|')[1:5] for line in lines if line.startswith('| ') and line[2].isdigit()]
assert len(rows)==6
rr=sum(q**int(k)*sum(s.Rational(int(u),int(den))*x**(2*i) for i,u in enumerate(nums.split(','))) for k,nums,den,rate in rows)
# Meiers, Saravani and Afshordi, Phys. Rev. D 93, 104008 (2016).
# Compare their expansion following (41) of arXiv:1511.08969.
zero(rr.coeff(q,1)+(13+x**2)/36)
zero(rr.coeff(q,2)-49*x**4/10692-29*x**2/4752+s.Rational(1057,14256))
# Couch, Eccles, Jacobson and Nguyen, JHEP 11 (2018) 044.
# Section IV gives the envelope argument. Here test the leading limit
# in (37) of arXiv:1807.02186 for the full sphere per unit Killing time.
zero(s.integrate(s.sqrt(1+x*x),(x,0,1))*4*s.pi-2*s.pi*(s.sqrt(2)+s.asinh(1)))
assert (s.hessian(l,(r,p)).subs({r:s.Rational(3,2),q:0,p:0})
        +s.sqrt(3)*s.diag(2,1)) == s.zeros(2)
print('fourth-order shape, Schwarzschild Hessian and leading limit checked')
def cut(expr):
    return sum(co*q**i*x**j for (i,j),co in s.Poly(expr,q,x).terms() if i<=5)
def power(form,n):
    base=form.subs(q,0)
    f=cut(form/base-1)
    out=term=s.S.One
    for j in range(1,6):
        term=cut(term*f)
        out+=s.binomial(n,j)*term
    return out
ss=cut(rr**2+q*x**2)
qq=cut(2*rr-rr**2-q-P*rr.diff(x)**2)
half=s.Rational(1,2)
ratio=cut(power(ss,half)*power(qq,-half))
inv=cut(power(ss,-half)*power(qq,half))
zero(cut((P*rr.diff(x)*ratio).diff(x)+(1-rr)*ratio+rr*inv/3))
density=cut(power(ss,half)*power(qq,half))
for i,row in enumerate(rows):
    rate=s.integrate(density.coeff(q,i),(x,0,1))
    zero(rate-s.Rational(row[-1].strip()))
    print('q^',i,'normalized rate',rate)
# Force polynomial residual to a single high Chebyshev mode, exact over QQ
n=44
m=s.zeros(n+2,n+2)
for i in range(n+1):
    g=x**(2*i)
    value=s.Poly((1+x*x)*((P*g.diff(x)).diff(x)-g)+x*P*g.diff(x),x)
    for (j,),co in value.terms():m[j//2,i]=co
for (j,),co in s.Poly(s.chebyshevt(2*n+2,x),x).terms():m[j//2,-1]=-co
w=m.inv(method='DM')*(-s.eye(n+2)[:,0])
err=abs(w[-1])
assert err<s.Rational(415,10**36)
print('exact endpoint residual norm',float(err))
print('W pole and equator',s.N(sum(w[:-1]),27),s.N(w[0],27))
# Integrate (w-x^2)/sqrt(1+x^2) using binomial about 3/2.
poly=s.Poly(sum(w[i]*x**(2*i) for i in range(n+1))-x*x,x)
a=s.Poly((2*x*x-1)/3,x)
b=s.Poly(1,x,domain=s.QQ)
approx=b
for j in range(1,72):
    b=b*a*s.Rational(1-2*j,2*j)
    approx+=b
total=sum(v/(i+1) for (i,),v in (approx*poly).terms())
# exact rational outer enclosure by alternating Machin sums and integer sqrt
def atan_bounds(d):
    lo=sum(s.Rational((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(40))
    return lo,lo+s.Rational(1,81*d**81)
l5,h5=atan_bounds(5)
l239,h239=atan_bounds(239)
u=10**44
root=s.integer_nthroot(2*u**2//3,2)[0]
tail=err+3*s.Rational(1,3)**72
low=2*(16*l5-4*h239)*(total*root/u-tail)
high=2*(16*h5-4*l239)*(total*(root+1)/u+tail)
assert s.floor(low*10**26)==s.floor(high*10**26)
assert low>s.Rational("2.60564929737745789098363494722629")
assert high<s.Rational("2.60564929737745789098363494722632")
print('C3 lower and upper rounded',s.N(low,34),s.N(high,34))
print('PASS')
