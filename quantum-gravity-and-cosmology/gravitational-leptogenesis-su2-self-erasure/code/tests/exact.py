"""Fresh symbolic calculations in a real frame. No imports from src."""
import sympy as s
def check(label,terms):
    for term in terms:
        result=s.simplify(term)
        assert result==0,(label,result)
    print(label,'exact zeros',len(terms))
x,y=s.symbols('x y',positive=True)
# Fundamental matrix for (yT,(yT)') of radiation evolution.
a,b=s.symbols('a b',real=True)
u=a*s.cos(y)+b*s.sin(y)
ic=s.solve([u.subs(y,x)-x,u.diff(y).subs(y,x)-1],(a,b))
T=u.subs(ic)/y
K=T**2-T.diff(y)**2
check('GKS solution, initial kernel, oscillator norm',[
 T-(s.sin(y-x)+x*s.cos(y-x))/y,K.subs(y,x)-1,ic[a]**2+ic[b]**2-1-x*x])
c,D,G0,Gf=s.symbols('c D Gi Gf')
check('matched, mismatch, reset, prefactor',[
 c*G0+c*(Gf-G0)-c*Gf,D+c*G0+c*(Gf-G0)-(D+c*Gf),
 (0+c*(Gf-G0))-c*Gf+c*G0,s.Rational(28*3*2,79*384)-s.Rational(7,1264)])
reg=s.sin(y)/y
K0=reg**2-reg.diff(y)**2
F=-y**2*reg*reg.diff(y)
check('primitive, oscillator dissipation',[
 F.diff(y)-y**2*K0,(reg**2+reg.diff(y)**2).diff(y)+4*reg.diff(y)**2/y])
t,q,l,h=s.symbols('t q lambda H',positive=True)
p,d,r,i=s.symbols('p d r i',real=True)
# Real and imaginary quadratures after removing the unit phase. Generic complex amplitude r+i*i.
rot=s.Matrix([[d-h*p,q*p],[-q*p,d-h*p]])*s.Matrix([r,i])
check('Maleknejad phase for any a',[
 rot.dot(rot)-(r*r+i*i)*(q*q*p*p+(d-h*p)**2)])
for power in [1,2]:
    env=(1-s.exp(-l*t))**power
    a0,A=s.symbols('a0 A',positive=True)
    rd=a0*(1+h*t)
    edge=A**2*(env/rd).diff(t)**2
    initial=A**2*l**2/a0**2 if power==1 else 0
    check('ramp '+str(power),[edge.subs(t,0)-initial,s.limit(edge,t,s.oo),initial+(0-initial)])
B,X=s.symbols('B X',real=True)
check('helicity and polarization polynomial',[
 sum(m*(1+m*B)**2*(1+m*X)/2 for m in (-1,1))-(2*B+(1+B*B)*X),
 4*4*s.pi*s.pi**2/(384*s.pi**2)*3/(2*s.pi)-s.Rational(1,16)])
# Coordinate-independent frame brackets -> Levi-Civita via Koszul, then curvature.
n,m,U,V,L,W=s.symbols('n m U V L W')
dot={n:2*n*(U+V),m:2*m*(U-V),U:L,V:W}
def deriv(e):return sum(e.diff(k)*v for k,v in dot.items())
bracket=s.MutableDenseNDimArray.zeros(4,4,4)
for j,k,r,N,B in [(1,2,3,n,U+V),(2,3,1,m,U-V),(3,1,2,0,-2*U)]:
    bracket[k,r,j]=N
    bracket[r,k,j]=-N
    bracket[0,j,j]=-B
    bracket[j,0,j]=B
sg=(-1,1,1,1)
def conn(a,c,b):
    return s.Rational(1,2)*sg[c]*(sg[c]*bracket[a,b,c]-sg[a]*bracket[b,c,a]+sg[b]*bracket[c,a,b])
gam=[s.Matrix(4,4,lambda i,j:conn(a,i,j)) for a in range(4)]
def R(a,b):
    o=gam[a]*gam[b]-gam[b]*gam[a]
    if a==0:o+=gam[b].applyfunc(deriv)
    if b==0:o-=gam[a].applyfunc(deriv)
    return o-sum((bracket[a,b,j]*gam[j] for j in range(4)),s.zeros(4))
G=8*(n+m)*(V**2-(n-m)**2/4)+24*(n-m)*U*V
pon=-4*sum(s.trace(R(0,j)*R(k,r)) for j,k,r in [(1,2,3),(2,3,1),(3,1,2)])
Ric=[sum(R(j,i)[j,i] for j in (1,2,3)).subs({U:0,V:0}) for i in (1,2,3)]
check('Koszul curvature minus G derivative and spatial Ricci',
      [s.expand(pon-deriv(G)),Ric[0]-(n*n-m*m)/2,Ric[1]+Ric[0],Ric[2]+(n-m)**2/2])
# Work and constraint. Independent magnetic gradient, no choice of stress average needed.
a,H,v,potential,Vp,D,ga,gb,C,g,w=s.symbols('a H v pot Vp D ga gb C g w')
X=s.Matrix(s.symbols('X:3'))
E=s.Matrix(s.symbols('E:3'))
P=s.symbols('p:3',nonzero=True)
d=[U+V,U-V,-2*U]
B=-s.Matrix([s.diff(g*s.prod(X)+w*(X[0]-X[1])**2/2,x) for x in X])
S=[E[j]**2/P[j]+P[j]*B[j]**2 for j in range(3)]
A=(n-m)**2/4
J=3*U**2+V**2+A
rho=a*a*v*v/2+a**4*potential+sum(S)/2+D
Hp=(4*a*a*potential-v*v-6*U**2-2*V**2+2*A)/6-H**2
dot.update({a:a*H,H:Hp,potential:Vp*v,v:-(2*H+a*ga)*v-a*a*Vp+C*E.dot(B)/a**2,
 D:a**3*ga*v**2+a*gb*sum(E[j]**2/P[j] for j in range(3)),
 U:-2*H*U-2*A/3+(2*S[2]-S[0]-S[1])/(6*a**2),
 V:-2*H*V-(n*n-m*m)/2+(S[1]-S[0])/(2*a**2)})
for j in range(3):
    dot[P[j]]=2*d[j]*P[j]
    dot[X[j]]=E[j]
    dot[E[j]]=(2*d[j]-a*gb)*E[j]+P[j]*(-sum(P[k]*B[k]*B[k].diff(X[j]) for k in range(3))-C*v*B[j])
constraint=a*a*(3*H*H-J)-rho
check('full dissipative constraint derivative', [s.expand(deriv(constraint))])
# Axion signs in the Hessian and gauge equation.
phi,e,b,bp,z,zp,K=s.symbols('phi e b bp z zp K')
pot=g*(phi**2-z**2)*phi-K*z*z
mag=[-g*phi**2+(g*phi+K)*z,-g*phi**2-(g*phi+K)*z,-g*(phi**2-z**2)]
action=sum((s.exp(-2*l*b)*(e+l*zp)**2-s.exp(2*l*b)*B**2)/2 for l,B in zip((1,-1,0),mag))+C*v*pot
Q=s.Matrix([b,z,zp])
act2=(Q.T*s.hessian(action,Q).subs({b:0,z:0,zp:0})*Q)[0]/2
mass=K**2+2*g*K*phi+C*v*(K+g*phi)
dot={phi:e,e:g*phi**2*(C*v-2*g*phi),b:bp,z:zp,zp:-mass*z+2*e*bp+2*g*phi**2*(K-g*phi+C*v)*b}
check('gauge Hessian, metric stress',[s.expand(deriv(act2.diff(zp))-act2.diff(z)),
 s.expand(act2.diff(b)/4-((e**2-g**2*phi**4)*b+g*phi**2*(K+g*phi)*z-e*zp))])
# Nonzero examples for both inconsistent substitutions.
assert (c*G0+c*(Gf+G0)-c*Gf).subs({c:1,G0:1,Gf:0})==2
assert (l**2+ l**2).subs(l,1)==2
print('endpoint plus-sign mutants both leave 2 instead of zero')
