"""Reconstruct the inhomogeneous response in the compact variable v and
angular densities by symmetric tensor powers of a two-component rotation."""
import sympy as S
def check(x):
    if S.simplify(x)!=0:raise ValueError(x)
v,z,u,m,X,Y,c,A0,K0,g=S.symbols('v z u m X Y c A0 K0 g')
r=1/(1-v); p=r-1
def d(f):return (1-v)**2*S.diff(f,v)
def solve(expr,unknown,t):
    eq=[]
    for f in expr:
        eq.extend(S.Poly(S.cancel(f).as_numer_denom()[0],t).all_coeffs())
    sol,=S.linsolve(eq,unknown)
    return dict(zip(unknown,sol))
# Static dipole using K as the sole unknown.
a,b,h=S.symbols('a b h')
k=p**4/r*(a+b*v+h*v**2)
w=(r*d(k)-3*k)/2
ans=solve([p**2*d(w)-(2*p-3*p**2/r)*w-(6-4/r)*k,a+b+h-1],[a,b,h],v)
k,w=[S.factor(f.subs(ans)) for f in (k,w)]
print('incident',k,w)
# Use v=(r-1)/r so the regular and growing conditions are polynomial endpoints.
coeff=S.symbols('a:16')
def column(j):return sum(coeff[4*j+i]*v**i for i in range(4))
A,K,B,Z=[scale*column(i) for i,scale in enumerate([p**3*r,p**3*r,p**2*r,p**2*r])]
eq=[d(A)-3*A/r-2*B-(6-8/r)*Z+6*g*w/r,
    d(K)-3*K/r+2*Z-2*B/r-g*(3*k+6*w)/r**2,
    p**2*d(B)-(2*p-3*p**2/r)*B-2*A-(6-4/r)*K+3*g*p**2*w/r**2,
    p**2*d(Z)-(2*p-3*p**2/r)*Z+2*K-A/r-6*g*k/r,
    column(0).subs(v,1)-A0,column(1).subs(v,1)-K0]
sol=solve(eq,coeff,v)
for f in eq:check(f.subs(sol))
for f in (A,K,B,Z):print('static',S.factor(f.subs(sol)))
for f in (B,Z):
    entry=S.factor(S.cancel(f.subs(sol)/p**2).subs(v,0))
    check(entry-2*g-(A0-K0)/2)
    print('throat input',entry)
# Roots of Euler matrix for (A,K,p B,p Z). Verify complete singular complement.
M=S.Matrix([[0,0,2,-2],[0,0,2,-2],[2,2,3,0],[1,-2,0,3]])
print('indices',M.eigenvals())
if set(M.eigenvals())!={-2,0,3,5}:raise ValueError()
# Kernel of C at index 3 permits a leading lower field of order p^2.
b0,b1=S.symbols('b0 b1')
quad=z*z+b1*z+b0
f=(z*z-1)*quad.diff(z)-2*(z+u)*quad
qsol=solve([f.diff(z)],[b0,b1],z)
W=S.factor(f.subs(qsol))
a2,k2=S.Matrix([[2,2],[1,-2]]).inv()*S.ones(2,1)*W
print('quadrupole',quad.subs(qsol),S.factor(a2),S.factor(k2))
check(a2+4*k2)
f=sum(t*z**i for i,t in enumerate(coeff[:4]))+z**4
f=f.subs(solve([(z*z-1)*f.diff(z,2)-2*(z+u)*f.diff(z)-4*f],coeff[:4],z))
print('dipole inner and outer / k2',*[S.cancel(f.subs(z,i)/k2) for i in (-1,1)])
check(f.subs(z,-1)/k2-2-u)
check(f.subs(z,1)/k2+2-u)
# Rotation on homogeneous polynomials; replace squared half-angle factors by c.
def spin(l,m,s):
    G=(X+Y*v)**(l-s)*(-Y+X*v)**(l+s)
    return S.expand(G).coeff(v,l-m)*(-1)**s*S.sqrt(S.Rational((2*l+1)*S.binomial(2*l,l-s),S.binomial(2*l,l-m)))
def polar(expr):
    ans=0
    for (i,j),val in S.Poly(expr,X,Y).terms():
        if i%2 or j%2:raise ValueError('unpaired')
        ans+=val*((1+c)/2)**(i//2)*((1-c)/2)**(j//2)
    return S.expand(ans)
def even(expr):
    f=polar(expr)
    return S.expand((f+f.subs(c,-c))/2)
def mean(expr):return S.integrate(polar(expr),(c,-1,1))/2
t=(3*c*c-1)/2
for i in range(-2,3):
    R=spin(2,i,1); H=spin(2,i,2)
    J=spin(1,i,1) if abs(i)<2 else 0
    xi=mean((X*X-Y*Y)*J*R)
    check(20*xi**2-4+i*i)
    check(mean(2*X*Y*J*H)-2*xi)
    D=even(J**2); Q=even((4*H**2+R**2)/5); cross=4*xi*even(J*R)
    check(cross-(-3*i*t if abs(i)==1 else 0))
    check(Q-[1-t,1-t/2,1+t][abs(i)])
    check(D-[1-t,1+t/2,0][abs(i)])
    gain=S.factor((k2/(u*(u*u-1)))**2*5*4*xi**2)
    check(gain-S.Rational(4,9)*(4-i*i))
    print('m',i,'xi',xi,'D',D,'H',Q,'cross',cross,'gain',gain)
product=spin(1,1,1)*spin(2,1,1)
raw=polar(product)
avg=even(product)
check(raw-S.sqrt(15)*(1-c)**2*(1+2*c)/4)
check(avg+S.sqrt(15)*t/2)
check((avg+S.sqrt(15)*t/4).subs(c,1)+S.sqrt(15)/4)
print('m=1 angular product',S.factor(raw),'even / P2',S.cancel(avg/t),
      'actual minus submitted intermediate at pole',S.simplify((avg+S.sqrt(15)*t/4).subs(c,1)))
