"""Fresh symbolic reductions of the separated equations and residues."""
import sympy as s
i=s.I
r,w,h,a,A,n,u,c,x=s.symbols('r w h a A n u c x')
# Eliminate h^2+a^2=1 by replacing a^2 in metric, retaining a*m
# and compensating for terms linear in a times a.
D=(r-1)**2-h**2
K=(r**2+1-h**2)*w-2*a
V=(K**2+4*i*(r-1)*K)/D-8*i*w*r-A-(1-h**2)*w*w+4*a*w
def zero(z):
    p,q=s.cancel(z).as_numer_denom()
    assert not q.has(a) and s.rem(p,a*a+h*h-1,a)==0
d=3-2*i*w-2*i*(w-a)/h
g=-1+2*i*w-2*i*(w-a)/h
beta=(1+d)/2
# x=(r-r+)/(r-r-). Compute dlog Phi/dr without z.
L=i*w+(3+2*i*w-beta)/(r-1+h)+beta/(r-1-h)
xx=2*h/(r-1+h)**2
R=1-h+2*h/(1-x)
p,q,v=[s.cancel(z.subs(r,R)) for z in [D*xx**2,D*(s.diff(xx,r)+2*L*xx)-s.diff(D,r)*xx,D*(s.diff(L,r)+L*L)-s.diff(D,r)*L+V]]
zero(p-x*(1-x)**2)
b=(d+g)/2
P=4*i*w*h
U=d-4
V0=U*(P-d)-(A+(a*a-8)*w*w+P*(2*U+g-d)/4+(-1-b)*(b-2))
Z=P-2*U+g-d
J=2*U-g-1
T=(U-1)*(U-g)
zero(q-d-(Z-2)*x-(J+3)*x*x)
zero(v-V0-(1+J+T)*x)
Y=4-A-(w*a)**2+d*P/2-i*P*w-P+4*w*w+10*i*w
for z in [Z+2*(d+1)-P-4*i*w-6,V0+2*d-Y-d*(1+4*i*w)+20*i*w,d+1+Z+J-P,d+V0+T-Y]:zero(z)
# check coefficients of x^n
for k,t in [(1,(n+1)*(n+d)),(0,-2*n*n+Z*n+V0),(-1,n*n+J*n+T)]:
    j=n+k
    poly=(p*j*(j-1)+q*x*j+(V0+(1+J+T)*x)*x*x).expand()
    zero(poly.coeff(x,2-k)-t)
# angular, spin -2, azimuth 2
L=c+2/(1+u)
q=(1-u*u)*2*L-2*u
v=(1-u*u)*(s.diff(L,u)+L*L)-2*u*L+c*c*u*u+4*c*u-2+A-(2-2*u)**2/(1-u*u)
for k,t in [(1,-2*(n+1)*(n+5)),(0,n*n+(5-4*c)*n+4-A-c*c-6*c),(-1,2*c*n)]:
    j=n+k
    poly=s.cancel(-((1-u*u)*j*(j-1)+q*j*x+v*x*x).subs(u,x-1)).expand()
    assert s.simplify(poly.coeff(x,2-k)-t)==0
print('physical equations -> both recurrences, compressed combinations pass')
# formal radial tail invariant; leading coefficient and slope
z,y,v,b,f,t=s.symbols('z y v b f t')
m=s.symbols('m1:7')
M=1+sum(m[k-1]*t**k for k in range(1,7))
N=1+sum(m[k-1]*t**k*sum(s.binomial(-s.Rational(k,2),j)*t**(2*j) for j in range(4)) for k in range(1,7))
E=s.expand((1+z*t**2+y*t**4)*(N-M+(N-1)*(M-1))+(v*t**2+b*t**4)*(M-1)-m[0]**2*t**2+f*t**4)
for k in range(3):assert E.coeff(t,k)==0
assert s.expand(E.coeff(t,3).subs(m[1],(s.Rational(1,2)-v)/2))==0
for k in range(2,7):assert s.diff(E.coeff(t,k+1),m[k-1])==2*m[0]
print('formal radial cancellations through t^7 pass')
# weighted physical Wronskian. Unit waves and arbitrary first corrections.
j,k,l,b=s.symbols('j k l b')
U=r**3*(1+j/r)
V=(1+k/r)/r
z=(r*r+a*a)/(r*r-2*r+a*a)
W=(V*s.diff(U,r)-U*s.diff(V,r)+2*i*w*z*U*V)/(r*r-2*r+a*a)
assert s.limit(W,r,s.oo)==2*i*w
p,D1,D2,q,normal,n1,n2=s.symbols('p D1 D2 q normal n1 n2',nonzero=True)
def factor(u,v):
    # Local coordinate t=delta w along A(w). Include variable horizon
    # normalization and arbitrary linear terms of the incident basis.
    inc=(normal+n1*t)*(v+n2*t)*(D1*t+D2*l*t)
    out=normal*u*q
    dw=s.diff(2*i*(w+t)*inc,t).subs(t,0)
    return s.cancel(i*out/dw)
assert s.simplify(factor(1,1)-q/(2*w*(D1+l*D2)))==0
assert s.simplify(factor(s.exp(-i*w*b),s.exp(i*w*b))/factor(1,1)-s.exp(-2*i*w*b))==0
assert s.simplify(factor(-p/(4*w*w),-4*w*w)/factor(1,1)-p/(16*w**4))==0
# Weierstrass W=U((delta-mu)^2-k^2 t^2); numerator/U=H.
# Adding residues is a divided difference of H exp(-i delta T).
T,k,H0,H1,H2,m=s.symbols('T k H0 H1 H2 m',nonzero=True)
def res(sig):
    z=m*t*t+sig*k*t
    return (H0+H1*z+H2*z*z)*s.exp(-i*T*z)/(2*sig*k*t)
assert s.limit(t*res(1),t,0)==H0/(2*k)
assert s.limit(t*res(-1),t,0)==-H0/(2*k)
assert s.simplify(s.limit(res(1)+res(-1),t,0)-H1+i*T*H0)==0
assert s.simplify(res(1).subs(t,-t)-res(-1))==0
print('Wronskian, normalization, time shift, SN and Weierstrass residue identities pass')
