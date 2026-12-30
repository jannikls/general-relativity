"""Tail identities, operator transport and Gaussian recurrence."""
import sympy as s
def check(expr):
    assert s.cancel(expr)==0,expr

v=s.symbols('v',positive=True)
x=(3*v**2-1)/2
q=s.sqrt(s.Rational(3,2))
F=(x-1)*q*v/x
dx=lambda f:s.diff(f,v)/(3*v)
r=-(9*v**4+6*v**3+1)/(6*v**2*(1+v)*(3*v**2-1))
R=dx(r)-r**2
num=-(81*v**8+54*v**7-36*v**6-54*v**5-18*v**4-30*v**3-24*v**2+6*v+5)
den=36*v**4*(1+v)**2*(3*v**2-1)**2
check(F**2-(x+1/(2*x**2)-s.Rational(3,2)))
check(dx(F)-2*F*r-q)
check(R-num/den)
p=s.Poly(200*num+11*den,v)
assert p.count_roots(s.Rational(577,1000),s.oo)==0 and p.eval(1)>0
h=(3*v**2-1)*(5*v**5+15*v**4+14*v**3+8*v**2+4*v+2)/(18*v**5*(1+v)**3)
K=(135*v**9+480*v**8+588*v**7+402*v**6+231*v**5+172*v**4+94*v**3+58*v**2+44*v+16)/(54*v**7*(1+v)**4)
check(dx(h)-6*r*h-K)
t=s.Symbol('t',positive=True)
a=t*F+r
b=t*F+3*r+h/(q*t)
check(a*a+dx(a)-b*b+dx(b)-2*q*t+s.Rational(5,3)-K/(q*t)+h*h/(q*t)**2)
a,b=b,t*F+5*r+3*h/(q*t)
check(a*a+dx(a)-b*b+dx(b)-2*q*t+s.Rational(10,3)-4*K/(q*t)+8*h*h/(q*t)**2)
assert all(c>0 for c in s.Poly(s.fraction(s.factor(K-h**2))[0].subs(v,v+s.Rational(1,2)),v).all_coeffs())

# The scalar Gaussian recurrence follows by integration by parts.
from functools import lru_cache
n=s.Symbol('n',integer=True,positive=True)
@lru_cache(None)
def moment(i,j,k):
    if i<0 or j<0 or k<0:return s.Integer(0)
    if i+j+k==0:return s.Integer(1)
    w=i+2*j+3*k
    return s.expand((
        i*(6*n+4*(i-1)+16*j+24*k)*moment(i-1,j,k)
        + j*(4*(n-1)+4*(j-1)+16*k)*moment(i+1,j-1,k)
        +12*j*(j-1)*moment(i,j-2,k+1)
        +k*(2*(n-2)+4*(k-1))*moment(i,j+1,k-1))/(4*w))
S,U=s.symbols('S U')
D=s.Symbol('D')
d=n-1
W=U-d*S+3*n*d/4
Z=W/(2*d)
def avg(f):
    r,q=s.fraction(s.together(f))
    return s.factor(sum(c*moment(i,j,k) for (i,j,k),c in s.Poly(r,S,U,D).terms())/q)
for i,e in enumerate([1,0,9*n*d/8,3*n*d*(n+11)/8]): check(avg(W**i)-e)
def num(f):
    lap=6*n*f.diff(S)+4*d*S*f.diff(U)+2*(n-2)*U*f.diff(D)
    lap+=4*S*f.diff(S,2)+16*U*f.diff(S,U)+24*D*f.diff(S,D)
    lap+=(4*S*U+12*D)*f.diff(U,2)+16*S*D*f.diff(U,D)+4*U*D*f.diff(D,2)
    return 2*S*f.diff(S)+4*U*f.diff(U)+6*D*f.diff(D)-lap/2
def krylov(tensor):
    if tensor:
        norm=S**2*d/n-2*U
        cross=S**3-3*S*U+3*D-S*(S**2-2*U)/n
        end=S**4-4*S**2*U+2*U**2+4*S*D-(S**2-2*U)**2/n
        p=s.Integer(1)
        mu=2-1/(2*d)
        b=2+Z-mu
        b1=num(b)+b*b-4*b.diff(S)-4*S*b.diff(U)
        b2=4*b.diff(U)
    else:
        norm=s.Integer(1);cross=end=s.Integer(0);p=S-3*n/2
        mu=s.Rational(5,2)
        b=(2+Z-mu)*p
        b1=num(b)+(Z-mu)*b
        b2=0
    z0=avg(norm*p**2)
    check(avg(norm*p*b))
    a2=s.factor(avg(norm*b**2)/z0)
    a3=s.factor(avg((norm*b1+cross*b2)*b)/z0)
    a4=s.factor(avg(norm*b1**2+2*cross*b1*b2+end*b2**2)/z0)
    z=s.Symbol('z')
    A,B,C=((-40*z**2+81*z+9,-292*z**3+232*z**2+675*z+75,
            -768*z**4-84700*z**3+139651*z**2+65870*z+5487) if tensor else
           (129*z+17,1044*z**2+1275*z+155,79380*z**3+389907*z**2+159966*z+12639))
    for k,j in [(a2,A/32),(a3,B/64),(a4,C/1024)]:
        check(k-j.subs(z,1/d))

    if tensor:
        g=b1;h=b2
        t1=num(g)+(2+Z-mu)*g-4*g.diff(S)-4*S*g.diff(U)-4*U*g.diff(D)-(n+8)*h-8*D*h.diff(D)
        t2=num(h)+(4+Z-mu)*h+4*g.diff(U)+4*S*g.diff(D)-8*h.diff(S)-8*S*h.diff(U)
        t3=-4*g.diff(D)+8*h.diff(U)
    else:
        t1=num(b1)+(Z-mu)*b1
        t2=t3=s.Integer(0)
    P=[n,S,S**2-2*U,S**3-3*S*U+3*D]
    for i in range(4,7):P.append(s.expand(S*P[-1]-U*P[-2]+D*P[-3]))
    def pair(a,b):
        if not tensor:return a[0]*b[0]
        return sum(u*v*(P[i+j]-P[i]*P[j]/n) for i,u in enumerate(a,1) for j,v in enumerate(b,1))
    v=(t1,t2,t3)
    check(avg(pair((b,),v))/z0-a4)
    a5=avg(pair((b1,b2),v))/z0
    a6=avg(pair(v,v))/z0
    m=[1,0]+[s.cancel(f.subs(n,1+1/z)) for f in (a2,a3,a4,a5,a6)]
    # Connect the printed moment table to the symbolic calculation, including
    # the fifth and sixth moments separately from the combined margin.
    from pathlib import Path
    import re
    tex=(Path(__file__).resolve().parents[1]/'manuscript.tex').read_text()
    entries=re.findall(r'^\$(\d+)m_(\d)\$&\$([0-9,-]+)\$',tex,re.M)
    assert len(entries)==10
    for j,(scale,index,values) in enumerate(entries[5*int(tensor):5*int(tensor)+5],2):
        assert int(index)==j and int(scale)>0
        printed=sum(int(c)*z**i for i,c in enumerate(values.split(',')))
        check(int(scale)*m[j]-printed)
    u,v=(290,21) if tensor else (242,15)
    V=[1,-s.Rational(u,1000),s.Rational(v,1000)]
    x=mu.subs(n,1+1/z)-s.Rational(1034,1000)
    L=[x,V[0]+x*V[1],V[1]+x*V[2],V[2]]
    def dot(X,Y):
        return sum(a*b*m[i+j] for i,a in enumerate(X) for j,b in enumerate(Y))
    margin=s.Rational(15,1000)*dot(V,L)-dot(L,L)+dot([1],L)**2
    poly=s.Poly(512000000000000*margin,z)
    co=list(reversed(poly.all_coeffs()))
    target=([6189894234552,-101328993858301,-614262851903930,-2126485583197745,
             -9312154845831596,15232230208104000,-6528321450000000] if tensor else
            [9210823654922,-250746984118311,-1083140587828980,-3541513393893375,
             -15708486905437500,4576753125000000])
    assert co==target
    assert co[0]+sum(min(t,0)*s.Rational(1,60)**i for i,t in enumerate(co[1:],1))>0
    print('tensor' if tensor else 'scalar','sixth moment and residual checked')
krylov(False)
krylov(True)

# The determinant differential identity and norm shift (three colours).
X=s.Matrix(3,3,s.symbols('x:9'))
phi=X.det()
assert sum(phi.diff(x,2) for x in X)==0
for i in range(3):
    for j in range(3):
        check(sum(X[j,k]*phi.diff(X[i,k]) for k in range(3))-int(i==j)*phi)
# Gram differential in a single row direction. At diagonal G each perpendicular
# variation contributes 1/r_i^2 to Delta D / D, parallel variations see |det|.
r=s.symbols('r:3',positive=True)
t=s.Symbol('t')
for i in range(3):
    B=s.diag(*r).row_join(s.zeros(3,1))
    for j in range(4):
        Y=B.copy();Y[i,j]+=t
        D2=(Y*Y.T).det()
        check((2*D2*D2.diff(t,2)-D2.diff(t)**2).subs(t,0)/(4*D2.subs(t,0)**2)
              -int(j==3)/r[i]**2)
# Laguerre radial expectation coefficients.
a,y=s.symbols('a y')
for j,ratio in enumerate([1,1+3/(4*a),(32*a*a+80*a+33)/(32*a*(a+1))]):
    terms=s.Poly(s.assoc_laguerre(j,a-1,y)**2,y).terms()
    check(sum(c*s.rf(a+s.Rational(1,2),i) for (i,),c in terms)*s.factorial(j)/s.rf(a,j)-ratio)
print('Partners, determinant shift, radial expectations and Gaussian checks passed')
