"""Fresh symbolic checks independent of package imports, for remote execution."""
if not __debug__:raise SystemExit('Use normal Python')
from sympy import symbols, Matrix, diff, eye, zeros, Rational as R, simplify, cancel, binomial, factorial, cos, sin, log, series, expand, sqrt, pi, I
from flint import fmpq as Q, arb, ctx
ctx.threads=1
def check(cond,s):
    if not cond: raise ArithmeticError(s)
    print("PASS",s,flush=True)
x,y,u,L,al,be,ga,A,B,C=symbols('x y u L al be ga A B C',real=True)
P=1+L*(x*x+y*y)/4
s=1/P
abg=al+u*A,be+u*B,ga+u*C
a,b,g=abg
q=(a*(2-P)+b*x+g*y)/P
r=x,y
dt=[diff(s,i)/s for i in r]
for f in (q,diff(q,u)):
    check(all(cancel(diff(f,i,j)-dt[m]*diff(f,j)-dt[n]*diff(f,i)+
          int(m==n)*(sum(t*diff(f,k) for k,t in zip(r,dt))+L*s*s*f))==0
          for m,i in enumerate(r) for n,j in enumerate(r)), 'Hess(q or q_u) for arbitrary point data')
check(cancel(L*q*q+sum(diff(q,i)**2 for i in r)/s**2-L*a*a-b*b-g*g)==0,'canonical kappa all L')
check(cancel(sum(diff(t,i) for i,t in zip(r,dt))+L*s*s)==0,'Gauss curvature')
# Profile-symbol projection: rescale away q and s, put f_xy=f_xyy=0.
# F, F_x, F_y along these jet monomials. Delta F=0 to leading order.
J=Matrix([[0,-1],[1,0]])
F,Fx,Fy=Matrix([-A,0]),Matrix([0,-B]),Matrix([-B,0])
def select(c1,c2,c3):
    return Matrix([expand(c1[0,0]).coeff(A*B),expand(c2[0,1]).coeff(A*B),expand(c3[0,0]).coeff(B,2)])
cols=[]
for K in [eye(2),J]:
    for T in [eye(2),J]:
        def outer(X,Y):return (K*X)*(T*Y).T
        cols.append(select(outer(Fy,F)+outer(F,Fy),outer(Fx,F)+outer(F,Fx),outer(Fx,Fx)+outer(Fy,Fy)))
        cols.append(select(32*outer(F,Fy),32*outer(F,Fx),zeros(2)))
rows=Matrix.hstack(*cols)
print('dyad and box alternating, ordered pairs 11,12,21,22',rows)
check(rows==Matrix([[2,32,0,0,0,0,0,0],[1,32,0,0,0,0,-1,0],[1,0,0,0,0,0,1,0]]),'principal rows including unsymmetrized mixed box')
cg,dg=symbols('cg dg',real=True)
rot=cg*eye(2)+dg*J
pair=select(zeros(2),zeros(2),-72*rot*rot.T*Fx.dot(Fx))
check(Matrix([[1,-1,-1]])*rows==zeros(1,8) and expand(pair[0]-pair[1]-pair[2])==72*(cg**2+dg**2),'dual for static or dynamic jets')
# Independent spin/phase checks.
c,w,theta=symbols('c w theta',real=True)
def dx(H):return diff(H,x)+(c*c-1)*diff(H,c)
f=A*(-c*x-1)+B*c
F=expand(-c*dx(f)-(1-c*c)*f)
check(expand(dx(dx(f))+2*(1-c*c)*f)==0 and F==A,'equal poles + dipole')
v2=-2*c*F
v4=dx(v2)/2-3*c*v2
check(expand(v4-A*(1+5*c*c))==0,'spin raised axisymmetric profile')
H=Matrix([[cg,dg],[dg,-cg]])
T=simplify(-2*c*(-eye(2)*f/(2*c)-12*H*v4/(c*w**4)))
check(simplify((T-eye(2)*f)**2-eye(2)*(cg**2+dg**2)*(24*A*(1+5*c*c)/w**4)**2)==zeros(2),'square of normalized shift')
reg=cos(theta)*log((1+cos(theta))*theta/(2*sin(theta)))-1
split=24*(1+5*cos(theta)**2)*(theta/sin(theta))**4
check(series(reg,theta,0,4).removeO()==-1-theta**2/12 and series(split,theta,0,6).removeO()==144-24*theta**2-R(24,5)*theta**4,'independent subtracted series')
ctx.prec=220
def profile(t): return t.cos()*t.cos().atanh()-1
check(profile(arb(Q(335341648725,10**10))*arb.pi()/180)>0 and profile(arb(Q(335341648726,10**10))*arb.pi()/180)<0,'GR root enclosed 33.5341648725 to 33.5341648726 deg')
for th in (Q(1,100),Q(1,10),Q(2,5)):
    t=arb(th);print('critical',th,(profile(t)*t.sin()**4/(24+120*t.cos()**2)).str(17))
# Hypergeometric series for Jacobi (0,2m), n=J-m.
l,jj=symbols('l jj')
for m in (0,4):
    jet=1
    for d in (1,2):
        jet*= (l-m+1-d)*(l+m+d)/d**2
        expected=(l*(l+1)-m*(m+1))
        if d==2: expected*= (l*(l+1)-(m+1)*(m+2))/4
        check(expand(jet-expected)==0,('Jacobi',m,d))
mass,gap,j=symbols('mass gap j')
X=((1-2*j)*A+(41-2*j)*B-(A-B))/2
check(expand(mass**2*B-gap**2*X-gap**2*j*A-(mass**2-gap**2+gap**2*(j-20))*B)==0,'first spectral slack numerator')
# Consecutive differences of the model-dependent tails for arbitrary level n>1.
n,k,h=symbols('n k h')
def bt(n,h):
    return C*(1-n**-2-(n+1)**-2)-k*(2*h+1/n)/(n*(n+1))
check(cancel(bt(n,h)-bt(n-1,h-1/(n-1))-C*((n-1)**-2-(n+1)**-2)
             -k*(4*h/(n*(n*n-1))-1/(n*(n-1)**2)-1/(n*n*(n+1))))==0,'B induction step')
check(cancel(k/(n*(n+1))-k/(n*(n-1))+2*k/(n*(n*n-1)))==0,'A induction step')
check(cancel(1/(x*y)**2-(x**-2+y**-2)/(x+y)**2-2*(1/x+1/y)/(x+y)**3)==0,'square-triangle partial fractions')
