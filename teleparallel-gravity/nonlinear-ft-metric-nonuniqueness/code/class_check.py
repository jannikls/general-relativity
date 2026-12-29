"""Full spherical coframe in zero spin gauge. Run using Python 3 and SymPy."""
from itertools import product
import sympy as s
I = range(4)
triples = list(product(I,repeat=3))
P,H,g,q,w,z,L,k0,k1 = s.symbols('P H g q w z L k0 k1')
eta = [-1,1,1,1]
S = dict.fromkeys(triples,0)
for a,b,d,v in [(0,1,0,P),(1,1,0,H),(2,1,2,q),(3,1,3,q),(2,0,2,g),(3,0,3,g),
                 (2,0,3,-w),(3,0,2,w),(2,1,3,-z),(3,1,2,z),(1,2,3,2*L)]:
    S[a,b,d],S[a,d,b] = v,-v

def T(S):
    norm = sum(eta[a]*eta[b]*eta[d]*S[a,b,d]**2 for a,b,d in triples)
    mix = sum(eta[b]*S[a,b,d]*S[d,b,a] for a,b,d in triples)
    tr = sum(eta[d]*sum(S[a,a,d] for a in I)**2 for d in I)
    return norm/4+mix/2-tr

X = s.Matrix(4,4,s.symbols('x:16'))
eps = s.symbols('eps')
k = [k0,k1,0,0]
S1 = {(a,b,d):S[a,b,d]+eps*eta[a]*(k[b]*X[a,d]-k[d]*X[a,b]) for a,b,d in triples}
var = s.diff(T(S1),eps).subs(eps,0)

def check(a):
    val = s.cancel(a)
    if val != 0:
        raise AssertionError(s.factor(val))

check(T(S)-(-4*H*g+2*L**2-4*L*z-4*P*q+2*g**2-2*q**2))
Za = 2*(g-H)*k0-2*(P+q)*k1
expected = s.Matrix([[4*q*k1,-4*q*k0,0,0],[-4*g*k1,4*g*k0,0,0],
                     [0,0,Za,2*L*k1],[0,0,-2*L*k1,Za]])
for a,b in product(I,repeat=2):
    check(var.diff(X[a,b])-expected[a,b])
print("PASS unrestricted T and directional derivative, including rotation")

# Compact coframe variations in a moving basis, adapted from the independent
# check_regular.py. Here the angular derivative of n in frame axes is rotated.
raw = dict(zip(triples,s.symbols('U:64')))
scalar = T(raw)
Pi = {(a,b,c):scalar.diff(raw[a,b,c])-scalar.diff(raw[a,c,b])
      for a,b,c in triples}
r,u,v,b,t,d,U,Dt,Dd,DU,y = s.symbols('r u v b t d U Dt Dd DU y')
def chain(a,values):
    return sum(s.diff(a,key)*val for key,val in values.items())

def rows(tors,tn,xn,yn,d0,d1,e0,e1):
    rules = {raw[k]:s.sympify(S[k]).xreplace(tors) for k in triples}
    ss = {k:rules[raw[k]] for k in triples}
    pi = {k:s.cancel(Pi[k].xreplace(rules)) for k in triples}
    trace = [sum(ss[i,i,k] for i in I) for k in I]
    def angular(h,l):
        def R(A,i,k):
            # dn(E_A)*r = x e_A + y epsilon_{AB} e_B
            def entry(j):
                return xn*int(j==A) + yn*(int((A,j)==(3,2))-int((A,j)==(2,3)))
            return entry(i)*int(k==1)-entry(k)*int(i==1)
        return sum(R(A,h,k)*pi[k,A,l] + R(A,A,k)*pi[h,k,l] + R(A,l,k)*pi[h,A,k]
                   for A in (2,3) for k in I)/r
    def normal(a):
        num,den = s.cancel(a).as_numer_denom()
        if yn==y:
            num = s.rem(num,y**2+v**2-1,y)
        return s.factor(num/den)
    check(normal(scalar.xreplace(rules)-4*tn))
    changes = []
    for h,l in product(I,repeat=2):
        alg = 4*(tn-b)*int(h==l)+sum(pi[h,i,k]*ss[l,i,k]/2-pi[i,l,k]*ss[i,h,k]
                                      for i,k in product(I,repeat=2))
        div = e0(pi[h,0,l])+e1(pi[h,1,l])+d0*pi[h,0,l]+d1*pi[h,1,l]
        div -= sum(trace[k]*pi[h,k,l] for k in I)
        ang = angular(h,l)
        check(normal(alg-div-ang))
        if normal(ang) != 0:
            changes.append((h,l))
    if not changes:
        raise AssertionError("blind angular change")
    return changes

# Static case. d=E1(phi)/phi and b=U_potential/(4phi).
Ps = ((1-v*v)/(2*r)+r*b)/v
Ts = -Ps*(v-1)/r-(v-1)**2/(2*r*r)
static = {P:Ps,H:0,g:0,q:(v-1)/r,L:0,w:0,z:0}
def staticE1(a):
    return chain(a,{r:v,v:v*Ps-(v-1)*d,b:(Ts-b)*d})
print("PASS open equilibrium full 16 rows. Dropping angular term changes",
       rows(static,Ts,1,0,0,d,lambda a:0,staticE1))

# Rotating case. d=E0(phi)/phi, U = partial_s u / N, dot = partial_s / N.
ur = ((t-b)*r*r-u*u)/(2*r*u)
vr = (1-v*v+(t+b)*r*r)/(2*r*v)
V = u*(U+u*d)/v
Pr = vr+(U+u*d)/v
def dot(a):
    return chain(a,{u:U,v:V,y:-v*V/y,b:(t-b)*d,t:Dt,d:Dd,U:DU})
def dr(a):
    return chain(a,{r:1,u:ur,v:vr,y:-v*vr/y,d:-d*Pr/v,U:dot(ur)-U*Pr/v})
def E0(a):
    return dot(a)+u*dr(a)
def E1(a):
    return v*dr(a)
rotated = {P:Pr,H:-ur,g:u/r,q:0,L:y/r,w:-u*Pr/y,z:y/r-v*vr/y}
check(E0(v)-Pr*u)
check(E0(u)-Pr*v+(1-v*v+u*u)/(2*r)+r*b+u*d)
check(E1(v)-ur*u-(1-v*v+u*u)/(2*r)-r*b)
print("PASS rotating full 16 rows. Dropping angular term changes",
       rows(rotated,t,v,y,d,0,E0,E1))

# Stationary Schwarzschild metric but arbitrary time-dependent boost and
# angular rotation. Eliminate D using D=f0^2-j^2 at the event and set
# d_r D=(1-D)/r. Test the conservation law and its rotation term.
f0,j,x,jr,jt,pr,pt = s.symbols('f0 j x jr jt pr pt')
D = f0*f0-j*j
Dr = (1-D)/r
fr = (Dr/2+j*jr)/f0
ft = j*jt/f0
past = {P:fr-jt/D,H:jr-ft/D,g:-j/r,q:(f0-x)/r,L:y/r,z:f0*pr-j*pt/D+y/r}
flux_r = f0*x-1+r*(fr*x-f0*y*pr)
flux_t = r*(jt/f0-(jt*x-j*y*pt)/D)
Ts = T(S).xreplace(past)
check(s.expand(r**2*Ts/4-flux_r-flux_t).subs(y**2,1-x**2))
if s.cancel((r**2*Ts/4-flux_r-flux_t-r*f0*y*pr).diff(pr)) == 0:
    raise AssertionError("blind rotation flux control")
print("PASS rotated T=0 flux formula for general jets. Omitting the rotation derivative fails")

# At the final ramp of EXACT_END the unrotated values are stationary in j.
# Use the divided equation integral_0^1 Q_j(j_f+z*(j-j_f),L) dz = 0.
# With j_f=-a and r=2/a² derive the first two Taylor coefficients of j
# by implicit differentiation of that divided equation.
a = s.symbols('a',positive=True)
l = s.symbols('l')
R = 2/a**2
F0 = s.sqrt(1-a*a+j*j)
Qj = R*(F0**2-1-l/R)/F0**3
at = {j:-a,l:0}
Gj = Qj.diff(j).subs(at)/2
Gl = Qj.diff(l).subs(at)
Gjj = Qj.diff(j,2).subs(at)/3
Gjl = Qj.diff(j,l).subs(at)/2
Gll = Qj.diff(l,2).subs(at)
j1 = -Gl/Gj
j2 = -(Gll+2*Gjl*j1+Gjj*j1*j1)/Gj
check(j1+1/(R*a))
gap = (1-(1+l/R)/F0).subs(j,-a+j1*l+j2*l**2/2)
check(gap.diff(l).subs(l,0))
check(gap.diff(l,2).subs(l,0)/2-1/(12*R))
print("PASS central root Taylor expansion and 1-cos(psi) quadratic coefficient 1/(12r)")

# General profile data, including adjustable orientation constants.
p,M,W,wp,alpha,Uo,phi = s.symbols('p M W wp alpha Uo phi')
X = p*r**3/12
Uratio = Uo/phi
m = M-Uratio*r**3/12
c = -W-X+Uratio*r**3/12
F = 2*r*(m+c)+c**2
def dp(a):
    return chain(a,{p:1,M:-(2*M-W)*alpha,W:wp,phi:alpha*phi,Uo:-p*alpha*phi})
Y = dp(c)+c*alpha
check(dp(m)+(2*m+c)*alpha)
check(Y+wp+W*alpha+(1+2*p*alpha)*r**3/12)
check(dp(F)-2*(r+c)*Y+2*F*alpha)
check(dp((2*M-W)*phi**2)+wp*phi**2)
# Root identity eliminates M. This avoids assumptions about p, W or L.
L,Ar,R = s.symbols('L Ar R')
Mr = W+Ar-(W+L*Ar)**2/(2*R)
Fx = 2*R*x*(Mr-W-Ar*x**3)+(W+L*Ar*x**3)**2
def poly(n):
    return sum(x**i for i in range(n+1))
D1 = W**2+2*R*Ar*x*poly(2)-2*W*L*Ar*x*poly(1)-L**2*Ar**2*x*poly(4)
check(Fx-(1-x)*D1)
check(D1/poly(3)-(2*R*Ar+(W**2-2*R*Ar)/poly(3)
                    -2*W*L*Ar*x/(1+x*x)-L**2*Ar**2*x*poly(4)/poly(3)))
check((x**2/(2*s.sqrt(1-x**4))).diff(x)-x/(1-x**4)**s.Rational(3,2))
print("PASS arbitrary orientation profiles, signed transport, short-window cap and both finite-part identities")
