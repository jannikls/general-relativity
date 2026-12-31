if not __debug__:
    raise SystemExit("Disable Python optimization for these checks.")
"""Exact GH, midpoint, subtraction and equal-rod checks. The integer witness list is data only."""
import sympy as s
import json
from pathlib import Path
def ok(c,arg):
    if not c:raise RuntimeError(arg)
def z(e): ok(s.cancel(e)==0,e)
Q=s.Rational
Z,V=s.symbols('Z V')
E=s.eye(5)
E[0,1:]=s.Matrix(1,4,s.symbols('w:4'))
E[1,2:]=s.Matrix(1,3,s.symbols('a:3'))
diag=s.diag(-Z**-2,Z/V,Z*V,Z*V,Z*V)
z(E.det()**2*diag.det()+(Z*V)**2)
ok((V*Z*E.inv()*diag.inv()*E.inv().T)[2:,2:]==s.eye(3),'GH inverse')
print('arbitrary shifts, density and determinant PASS')
t,d,e,x,y=s.symbols('t d e x y')
h=s.Matrix([1,t,Q(1,3),-t*(t*t+Q(1,2))])
charges=[s.Matrix([q,1,-q,Q(1,2)]) for q in (1,-1)]
pair=s.Matrix([[0,0,0,2],[0,0,3,0],[0,-3,0,0],[-2,0,0,0]])/2
def bracket(a,b):return s.expand((a.T*pair*b)[0])
ds=4/(t**3-t)
z(bracket(*charges)-4)
def zn(M):
    v,k,l,w=M
    return (l+k**2/v,w+3*k*l/(2*v)+k**3/v**2)
indeterminates=s.symbols('v0:4')
Z0,mu0=zn(indeterminates)
quartic=s.cancel(indeterminates[0]*Z0**3-indeterminates[0]**2*mu0**2)
def invariant(M):
    return s.cancel(quartic.xreplace(dict(zip(indeterminates,map(s.cancel,M)))))
z(zn(h)[1])
mass=[]
for a,b in (charges,charges[::-1]):
    z(bracket(h+b/ds,a))
    asymp=h+e*a
    # mu(infinity)=0, so vary log V + 3 log Z.
    m=s.factor(s.diff(s.log(asymp[0])+3*s.log(zn(asymp)[0]),e).subs(e,0)/4)
    mass.append(m)
    center=zn(a/e+b/d+h*ds/d)
    z(s.cancel(center[1]).subs(e,0))
    print('center Z',s.factor(s.cancel(center[0]).subs(e,0)),'mass',m)
M=sum(mass)
z(ds/M-4*(3*t*t+1)/(9*t*t*(t*t-1)))
delta=-d**3/4
z(s.diff((d+e*delta)*(1+e*(d+e*delta)**2/4),e).subs(e,0))
mid=M*d**2/4
cm=s.factor(mid-((mass[0]-mass[1])*d/2)**2/M)
k=s.diff(mid,d)*delta/(2*M**5)
z(k+(mid/M**3)**2)
z(cm-mass[0]*mass[1]*d**2/M)
k2=s.cancel(k.subs(d,ds).subs(t,2))
z(k2+Q(28561,8503056))
z((mid/cm).subs(t,2)-Q(81,17))
print('mid/CM',s.cancel((mid/cm).subs(t,2)),'k at t=2',k2)
# Check spacelikeness of the counterexample. Bernstein-type test on -1<y<1.
H=h.subs(t,2)+3*(charges[0]/(x-y)+charges[1]/(x+y))
W=12*(1-y*y)*(x-1)/(x*x-y*y)
z(s.diff(W,y)-(x*x-1)*bracket(H,H.diff(x))/3)
z(s.diff(W,x)+(1-y*y)*bracket(H,H.diff(y))/3)
X,Y=s.symbols('X Y')
for f in (H[0]*zn(H)[0],invariant(H)*(x*x-1)*(1-y*y)/9-W*W):
    coeff=[]
    for poly in s.cancel(f.subs({x:1+X,y:(Y-1)/(Y+1)})).as_numer_denom():
        c=s.Poly(poly,X,Y).coeffs()
        ok(min(c)>0 or max(c)<0,c)
        coeff.append(s.sign(c[0]))
    ok(coeff[0]==coeff[1],coeff)
print('t=2 omega and positivity in entire open prolate domain PASS')
# At fixed poles, use degree in pole strengths of log I. Extract order 5
# by exact interpolation at five angles (max angular degree four).
u,w=s.symbols('u w')
def log5(angle):
    A=h.subs(t,2)
    for i in range(5):
        A=A+w*(charges[0]+(-1)**i*charges[1])*u**(i+1)*s.legendre(i,angle)/3**i
    a=s.Poly(invariant(A),u)
    c=[a.nth(i)/a.nth(0) for i in range(6)]
    f=[0]
    for i in range(1,6):
        f.append(s.expand(c[i]-sum(j*c[i-j]*f[j] for j in range(1,i))/i))
    return -s.diff(f[5],w).subs(w,1)/4
f=s.interpolate([(v,log5(v)) for v in [-1,Q(-1,2),0,Q(1,2),1]],y)
contact=Q(5,2)*s.integrate(f*s.legendre(2,y)**2,(y,-1,1))
z(contact+Q(11906101996,23391459))
print('fixed-pole contact',contact,'shift',s.cancel((delta*s.diff(mid,d)).subs(d,ds).subs(t,2)))
# Derivatives on the double cover. Reduce in x, not the radical.
R=s.Symbol('R')
A=x*x-1
B=1-y*y
def grad(f,v):return f.diff(v)+v/R*f.diff(R)
def zero(e):
    num=s.together(e).as_numer_denom()[0]
    ok(s.rem(num,x*x-B-R*R,x)==0,'rod residual')
g=(x+1)**2*(x+R)/(2*R*(x*x-y*y))
w1,w2=[(x+j*y+R-1)/(x+j*y+R+1) for j in [-1,1]]
zero(w1*w2-(x-1)/(x+1))
zero(g*w1*w2*(x*x-y*y)/A-(1+x/R)/2)
for j,w0 in [(1,w1),(-1,w2)]:
    z((grad(w0,x)/(2*B*g)).subs({x:1,R:j*y})-Q(1,8))
    z((g*w1*w2).subs({y:j,R:x})-1)
# Weyl gradients expressed using the separable coordinate Jacobian.
def cyl(f):
    m=grad(f,x)/f/2
    n=grad(f,y)/f/2
    return A*B*(x*m-y*n)/(x*x-y*y),(A*y*m+B*x*n)/(x*x-y*y)
rad,ax=cyl(g)
us=[cyl(q) for q in (w1,w2,A*B/(w1*w2))]
zero(2*rad+1-sum(a*a-A*B*b*b for a,b in us))
zero(ax-sum(a*b for a,b in us))
print('neutral rod periods and both Weyl equations PASS')
seen=set()
for line in Path('src/even.jsonl').read_text().splitlines():
    l,m,terms=json.loads(line)
    f=sum(c*x**i*y**j*R**a for i,j,a,c in terms)
    zero(grad(A*grad(f,x),x)+grad(B*grad(f,y),y)-m*m*(1+x/R)*f/(2*B))
    for j in [-1,1]:
        g=f
        for a in range(m//2):
            z(g.subs({y:j,R:x}))
            g=grad(g,y)
    z(f.subs({R:-R,x:-x})-(-1)**l*f)
    top=s.Poly(f.subs(R,x),x)
    ratio=s.cancel(top.LC()/s.assoc_legendre(l,m,y))
    ok(top.degree()==l and ratio.is_Rational and ratio!=0 and all(i+a<=l for i,j,a,c in terms),(l,m))
    print(l,m,'regular parity zero, leading P_l^m factor',ratio)
    seen.add((l,m))
ok(seen=={(2,0),(3,0),(2,2),(3,2),(4,2),(4,4)},seen)
