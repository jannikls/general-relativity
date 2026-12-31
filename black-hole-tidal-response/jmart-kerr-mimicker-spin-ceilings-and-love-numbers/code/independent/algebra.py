"""Independent exact checks, with only a read-only comparison to the scalar CSV at the end of the scalar test."""
from fractions import Fraction as F
import csv,math
import sympy as s
if not __debug__:raise SystemExit('checks required')
Q=s.Rational; root=s.sqrt
def scalar(l,m):
    # Solve conjugated ODE in *descending powers of x* with unit source.
    a=[F(0)]*(l+3);a[l]=1
    for i in reversed(range(l)):
        a[i]=F(i+1,i*(i+1)-l*(l+1))*((i+2)*a[i+2]-2*m*a[i+1])
    # In z=1/x, (1-z^2) w'=-m w. No gamma functions or degree ladder.
    w=[F(1),-F(m)]
    for k in range(1,2*l+1):w.append(((k-1)*w[k-1]-m*w[k])/(k+1))
    tail=sum(a[i]*w[l+1+i] for i in range(l+1))
    assert sum(a)>0
    exact=F((-1)**(l+1)*math.prod(range(m-l,m+l+1)),math.prod(range(1,2*l+2,2))*math.prod(range(1,2*l,2)))
    assert tail==exact and (tail==0)==(m<=l)
    return tail
out={(l,m):scalar(l,m) for l in range(21) for m in range(51)}
with open('multipoles/src/pairs.csv') as a:
    tab=list(csv.reader(a))[1:]
    assert len(tab)==len({(u,v) for u,v,_,_ in tab})==429
    for u,v,k,h in tab:assert out[int(u),int(v)]==F(k)==F(h)
print('scalar',len(out),'exact descending solves, matched all 429 rows; K24(order)=',out[2,4])
x,c=s.symbols('x c')
# Reconstruct the rational GRS polynomial from seed products.
D=x*(x+2)+4*(1-c*c);a=D+10*(x+4+4*c);b=D+18*(x+4-4*c)
g=s.cancel((a*D-216*(x+6-6*c)**2)/b)
u=Q(2,3);v=Q(10,3);V=(1+u)*(1+v)
I=s.expand(V*a*b-(V-1+u*v)*a*D+u*v*g*D)
J2=4*3*5*9*V
U=s.cancel((I+J2*x*x)/D-D)
M=U.coeff(x)/4;dip=U.coeff(c)/4
T=s.cancel(((x+2)*I-4*J2*x*(1-c*c))/D)
assert T==s.expand(T)
for expr in [a+u*(a-g),a+v*(a-g),T]:
    # After y=1-w, split into positive Bernstein coefficients on w in [0,2].
    h=s.symbols('h')
    coef=s.Poly(s.cancel((1+h)**2*expr.subs(c,(1-h)/(1+h))),x,h)
    assert min(coef.coeffs())>0 and coef.nth(0,0)>0 and coef.nth(0,2)>0
print('GRS positive polynomials after compactification, U=',U,'T=',T)
# Highest harmonics from the asymptotic Cartesian coordinates, independently expanded.
z,t=s.symbols('z t')
r=1/z+2*z*(1-t*t);y=t-2*t*z*z*(1-t*t)
# Work with normalized Laurent factors expanded through z^3.
du=1+z**2*(7-8*t*t)
assert s.expand((z*z*D.subs({x:r-1,c:y})-du)).series(z,0,4).removeO()==0
iv=1+z**2*U.subs({x:r-1,c:y})/du-J2*z**4*(r-1)**2/du**2
gt=-iv**(-Q(1,2));gp=2*root(J2)*(r-1)*z*z*(1+4*t*t*z*z)/du*gt
coeff=lambda f:[s.expand(f.series(z,0,4).removeO()).coeff(z,i).coeff(t,i-1) for i in (1,2,3)]
A,B=coeff(gt),coeff(gp)
assert A==[50,-160,300] and B==[-20*root(39),0,-200*root(39)]
J=-B[0]/2;M2=A[2]/3-dip**2/M;S2=-2*dip*J/M
kap=-M*M2/J**2;cur=M*S2/J**2
assert (M,dip,J,M2,S2,kap,cur**2)==(25,-80,10*root(39),-156,64*root(39),1,Q(256,39))
assert abs(S2)>2*J**2/M and (kap-1)**2+cur**2>1
print('AC leading coefficients',A,B,'CM',M,J,M2,S2,kap,cur,'spin',s.N(J/M**2,16))
N,p,q,A,B=s.symbols('N p q A B',positive=True)
J0,M0,m0,k,h=s.symbols('J0 M0 m0 k h',positive=True)
K=(m0**2-A*M0**2)/J0**2;C=-2*m0/J0
assert s.simplify(C**2-4*K-4*A*M0**2/J0**2)==0
assert s.expand((k-1)**2+h*h-(1+k*k+h*h/2+(h*h-4*k)/2))==0
assert s.limit(-4*p*q/((N-1)*(p+q)**2),p,s.oo)==0
print('extremal h=1 all unit charges area',4*s.pi*root(1-Q(1,4)), 'D=0; dyonic corner orders',[(1,abs(-1-2*n)) for n in (50,44)])
# Running solution: recover coefficients of affine part by independent point interpolation.
def running():
    N=2*root(3);d=N-3
    # a=t^2. Divide every odd field by t before doing polynomial arithmetic.
    a,y=s.symbols('a y')
    ga=s.expand(-3/(2*d)+a*(5-N)/(16*d**3))
    def simplify(z):return s.cancel(z,extension=root(3)).expand().collect(a,func=s.radsimp).expand()
    ga=simplify(ga)
    h=simplify(1-a*ga**2)
    def sample(x,y):
        r=x+4;u=r-N-2*y;v=r+N+2*y;D=x*(x+2)+4*(1-y*y)
        b=simplify(ga*(v-2*N)*u**2-3*r*u+a*((-d-4*y)*u-2*d*v)/(2*d**2))
        j=simplify(2*((ga*u-a/d**2)*D-b)/(u*x))
        return j,simplify((((u+a/d)**3*v*D-a*b*b)/u**2+a*j*j*x*x/4)/D-h*D)
    j,V=sample(1,0);B=sample(2,0)[1]-V;Y=sample(1,1)[1]-V;L=V-B
    for i,l in [(3,-1),(7,Q(1,2)),(4,1)]:
        jj,t=sample(i,l);assert simplify(jj-j)==simplify(t-B*i-Y*l-L)==0,(simplify(jj-j),simplify(t-B*i-Y*l-L))
    j2=simplify(j*j*a);minimum=24-6*N
    rem=simplify((Y**2-4*B**2+4*j2*h/3)/(a-minimum)**2)
    co=s.Poly(rem.subs(a,y+(N-2)*d),y).all_coeffs()
    assert len(co)==5 and all(t.is_positive for t in co)
    at=lambda z:s.simplify(z.subs(a,minimum))
    assert at(Y)==0 and at((Y**2-4*B**2)/(4*j2*h))==-Q(1,3)
    assert all(at(v)>0 for v in [h,j2,B,L,4*h+2*B+L-j2/4,a-(N-2)*d])
    print('running floor -1/3 attained at flux ratio squared',s.simplify(minimum/N**2),'surplus coefficients',co)
running()
# Spin. Check the derivative directly and take a distinct sharpness path with unequal boosts.
A=N-1;U=1+u+v
u,v,z=s.symbols('u v z',positive=True); V=(1+u)*(1+v);U=1+u+v
S=p+q*U
assert s.expand(S**2-2*(1+U)*p*q-(p-q)**2-q*q*(U**2-1))==0
assert s.expand((1+U)**2-4*V-(u-v)**2)==0
assert s.expand(p*q*U-A*(S+1)-(p-A)*q*(U-1)-(p*q-A*(p+q+1)))==0
w=2*N-1;T=2*(w+root(w*(w+1)))
f=(z*z-4*N*(z+1))/z**4
assert s.cancel(f.diff(z)+2*(z*z-6*N*z-8*N)/z**5)==0
assert s.expand(w**3-8*N*A**2)==4*N**2-2*N-1
assert s.expand((w**3-8*N*A**2).subs(N,z+4))==4*z*z+30*z+55
# Test both branches of unit ratio as N varies. V=(1+t)(1+2t).
t=s.symbols('t',positive=True)
U=1+3*t; V=(1+t)*(1+2*t)
a=N*U/A+V
r=s.symbols('r')
poly=s.Poly(A*(r+U)**2-4*r*(N*U+A*V),r)
assert s.cancel(poly.discriminant()-16*A**2*a*(a-U))==0
assert s.limit(root(N)*A/(w*(root(w)+root(2*N))),N,s.oo)==root(2)/8
for n in (2,3,7,100):
    N=n*n; A=N-1; w=2*N-1;bound=n*A/(w*(root(w)+root(2*N)))
    for direction in [0,1,-1]:
        t=Q(1,10**9);U=1+3*t;V=(1+t)*(1+2*t)
        b=N*U/A+V
        R=(root(b)+direction*root(b-U))**2 if direction else s.Integer(1)
        q=(A*(R+1)+root(A*A*(R+1)**2+4*R*A))/(2*R)
        p=R*q
        J2=N*A*p*q*V
        chi=4*root(J2)/(p+q*U)**2
        if direction:
            assert s.simplify(N*(R-U)**2-(R+U)**2-4*A*R*V)==0
        gap=s.N((bound if direction else n/(n+root(A)))-chi,24)
        assert 0<gap<10**(-7)
        print('winding',n,'unit branch +/- or general 0',direction,'chi',s.N(chi,16),'gap',gap)
print('all cap',s.N(4-2*root(3),20),'unit cap',s.N(root(2)/8,20))
# Charge projection via the 3 eigenvalue interpolation at the rational sample.
N=975;T=1600;D=3;Y=200*root(39);em=10+81*(Q(10,9)+Q(130,9))+54*Q(85,9)
assert em==1780
Wtwo=s.Matrix([[T-25**2,Y],[Y,N]])/D
Wone=(s.diag(em,em-4*25**2)-4*s.Matrix([[T,Y],[Y,N]]))/D
P0=s.eye(2)-Wone-Wtwo
assert Wtwo.det()==-Q(203125,3)
coeff=[(-1)**(3+i)*16*math.factorial(2-i)*math.factorial(2+i)*Q(math.prod(range(2,7)),math.factorial(4)*math.factorial(5)) for i in range(3)]
K=sum((z*P for z,P in zip(coeff,[P0,Wone,Wtwo])),s.zeros(2))
assert K[0,0]==K[1,1]==-87616 and K[0,1]==-16000*root(39) and K.det()<0
print('spin channels',coeff,'projector det',Wtwo.det(),'K',K,'enhancement',K[0,0]/coeff[0])
print('PASS')
