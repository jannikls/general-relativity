"""Schwarzschild: operator on generating functions, direct ODE differentiation, exact rational jets."""
from sympy import *
def simple(e):return cancel(expand(e))
def ok(e):
    v=expand(together(e).as_numer_denom()[0])
    assert v==0,v
r,M,t,mu,phi,w,j,a,b,p,q,n,H,J=symbols('r M t mu phi w j a b p q n H J')
F=1-2*M/r
X=lambda f:F*diff(f,r)
L=cancel(X(r**2/F)/(r**2/F))
def U(s,J):return F*(J-s*(s-1)+6*(s-1)*M/r)/r**2
# shift each derivative by an independent exponential weight; all operator coefficients tested
R,T,m,k=symbols('R T m k')
Z=1-mu**2
for s in (1,2):
    A=1/(r*F**s)
    delta=lambda e,sign:(-Z*(diff(e,mu)+m*e)+sign*I*k*e)/sqrt(2*Z)/r
    beta=mu/(2*r*sqrt(2*Z))
    inner=(T*A-X(A)-R*F*A)/2+(-F/(2*r)-s*M/r**2)*A
    ok(inner-(T-R*F)*A/2)
    bar=delta(A,-1)+2*s*beta*A
    oper=(X(inner)+(T+R*F)*inner)/F+(2*s+1)*inner/r-delta(bar,1)+2*(s-1)*beta*bar+3*(s-1)*M*A/r**3
    ang=-m*m*Z+2*mu*m-(k*k+2*I*s*mu*k-s*s)/Z
    ok(-2*F*oper/A-X(F*R)-(F*R)**2+T*T-s*L*(F*R-T)+U(s,ang))
    print('full differential symbol spin',s,'agrees')
# Jacobi check using logarithmic derivative of the angular weight
count=0
for s in [1,2]:
    for l in range(s,9):
        for az in range(-l,l+1):
            u,v=abs(az+s),abs(az-s)
            f=jacobi(l-max(s,abs(az)),u,v,mu)
            assert degree(f,mu)+(u+v)//2==l and LC(Poly(f,mu))!=0
            logd=u/(2*(mu-1))+v/(2*(mu+1))
            df=diff(f,mu)+f*logd
            ok(-diff(Z*df,mu)-logd*Z*df+(az*az+2*s*mu*az+s*s)*f/Z-l*(l+1)*f)
            count+=1
print('angular eigenvalues and leading powers',count)
# Branch B radial relations, including the 6 factor from the polynomial middle coefficient
c,Y,K,d,U0=symbols('c Y K d U0')
v=solve([Y-4*d+c-3*K,Y+3*c+U0-2*d+c-6*K],[Y,K])
ok(v[Y]-U0-6*d-2*c)
ok(-X(r*r/F**3)/(2*r*r/F**3)-3*M/r**2+F/r)
def comm(V,B,l,P,Q,res,expected):
    # q=V/p-l: solve directly for D- p and then impose [D+,D-]p=0
    q=V/p-l
    y=cancel((B-X(q))/diff(q,p))
    C=factor((X(y)+diff(y,p)*B-X(B)).subs(p,0))
    ok(C-expected)
    ok(X(P)-B);ok(X(Q)-B)
    const=Poly(cancel(r**4*(P*(Q+l)-V)),r).nth(0)
    ok(const-res*M**2)
    print('commutator constant',C,'final',const)
V=cancel(U(2,2*j*(2*j+1))/2-U(1,j*(j+1)))
B=cancel(U(1,j*(j+1))-V)
P=a-(j+1)/r+3*M/(2*r**2)
comm(V,B,L,P,P+b,-Rational(3,4),-3*M*j*(j+1)*F**2/(r**3*(3*M+(j*j-1)*r)))
comm(U(2,J)-X(L),X(L),2*L,L+a,L+b,96,12*M*F**2*(J-1)/(r**4*(J-6*M/r)))
l=cancel(X(r/F)/(r/F))
strict=Poly(cancel(r**4*(X(l)+(l+a)*(l+b)+F*(2*l+a+b)/r+F*J/r**2)),r)
ok(strict.nth(0)-16*M*M)
print('strict scalar constant',strict.nth(0))
for sign in [1,-1]:
    S0=1/(r+sign*I*a*mu)
    op=(diff((r**2*F+a*a)*diff(S0,r),r)+diff(Z*diff(S0,mu),mu))/(r*r+a*a*mu*mu)
    ok(op+2*M*S0**4)
print('Kerr scalar both signs and Schwarzschild limit OK')
# Direct induction of derivatives from master ODE, independent of stated C, U identities
f,g=symbols('f g')
master={}
for sign in [1,-1]:
    J0=2*n+2
    V=F*(J0-6*M/r)/r**2 if sign==1 else 2*F*(n**2*(n+1)*r**3+3*n*n*M*r*r+9*n*M*M*r+9*M**3)/(r**3*(n*r+3*M)**2)
    l=L if sign==1 else L-6*M*F/(r*(n*r+3*M))
    def D(e):return (X(e)+g*diff(e,f)+(w*w+V)*f*diff(e,g))
    Y=V*f+(2*w+l)*(g+w*f)
    d=D(Y);dd=D(d)
    det=diff(Y,f)*diff(d,g)-diff(Y,g)*diff(d,f)
    ok(det-4*F**2*(n*(n+1)-sign*3*M*w)/r**4)
    ok(dd-w*w*Y+2*L*(d-w*Y)-U(2,J0)*Y)
    master[sign]=[Y,d,w*Y,dd-w*w*Y]
    print('map sign',sign,'det verified')
A0=H0=hits=0
for i in range(1,97):
    mass=Rational(i+4,19);rad=mass*(3+Rational(i,13));pt={M:mass,r:rad,mu:Rational(1,3)}
    jets=[]
    for sign,subs,pol in [(1,{n:2,w:Rational(1,7),f:1,g:Rational(5,11)},Z),(-1,{n:5,w:Rational(-2,9),f:Rational(4,3),g:Rational(-3,5)},mu*Z)]:
        vals=[e.xreplace(pt|subs) for e in master[sign]]
        jets.append(Matrix([pol*v for v in vals]+[diff(pol,mu,j)*vals[0] for j in (1,2)]).subs(pt))
    for k0,jet in enumerate(jets+[sum(jets,zeros(6,1))]):
        y,dx,dt,diff2,dy,dyy=jet
        assert y!=0
        # normalized log equation for sqrt(Y) multiplied by 4Y^2
        grad=(dx**2-dt**2)/y**2
        A0=y**2*(2*diff2/y-grad+2*L*(dx-dt)/y+F/r**2*(2*Z*dyy/y-4*mu*dy/y-Z*(dy/y)**2-4/Z))
        H0=y**2*(diff2/y-grad-X(L))
        a0,h0=[e.subs(pt) for e in [A0,H0]]
        assert a0.is_Rational and h0.is_Rational and a0*h0!=0
        hits+=1
        if i==1:print('jet',k0,'exact',a0,h0,'decimals',N(a0,18),N(h0,18))
print(hits,'exact nonzero jets (including 96 sums), rejected by both tests')
# Direct radial equation on R1 and R2=r R1^2. Sylvester determinant via lowest coefficients.
v,l1,l2=symbols('v l1 l2')
def radial(s,w,J):
    delta=r*(r-2)
    return (s+1)*diff(delta,r)/delta,((-w*w*r**4+2*s*(r-1)*w*r*r)/delta-4*s*w*r-J+s*(s+1))/delta
P,Q=radial(1,w/2,l1);p2,q2=radial(2,w,l2)
vp=-Q-P*v-v*v
eq=expand(2*vp+(2*v+1/r)**2-1/r**2+p2*(2*v+1/r)+q2)
# specify clearing denominators explicitly
poly=[Poly(cancel(e*scale),v) for e,scale in [(eq,2*r**2*(r-2)**2),(diff(eq,r)+vp*diff(eq,v),2*r**3*(r-2)**3)]]
a,b=[f.all_coeffs() for f in poly]
mat=Matrix([[0]*i+a+[0]*(2-i) for i in range(3)]+[[0]*i+b+[0]*(1-i) for i in range(2)])
print('explicit-clearing leading term',Poly(mat.det(method='domain-ge'),r).terms()[-1])
print('PASS')
