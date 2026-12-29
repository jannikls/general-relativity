"""Exact tests of the linearized field equations."""
from itertools import product
import sympy as s

def zero(e):
    rows = list(e) if isinstance(e,s.MatrixBase) else [e]
    for v in rows:
        assert s.cancel(v) == 0, v

def differs(e):
    assert s.cancel(e) != 0

V=s.Matrix
diag=s.diag(-1,1,1,1)
a=s.symbols('p_T h_T q_T g_T')
pT,hT,qT,gT=a
w,k,l,v=s.symbols('w k l v')
P,Q,r=s.symbols('P Q r',nonzero=True)
xi=V([w,k,l,0])
g=V([P,Q,0,0])
I=range(4)
triples=list(product(I,repeat=3))
tors=dict.fromkeys(triples,s.S.Zero)
for i,j,h,x in [(0,1,0,pT),(1,1,0,hT),(2,1,2,qT),(3,1,3,qT),(2,0,2,gT),(3,0,3,gT)]:
    tors[i,j,h],tors[i,h,j]=x,-x
def T(d):
    return sum(diag[i,i]*diag[j,j]*diag[h,h]*d[i,j,h]**2/4+diag[j,j]*d[i,j,h]*d[h,j,i]/2
               for i,j,h in triples)-sum(diag[i,i]*sum(d[j,j,i] for j in I)**2 for i in I)

basis=[]
for i in range(3):
    K=s.zeros(4)
    K[i+1,0]=K[0,i+1]=1
    basis.append(K)
for i in range(3):
    x,y,z=s.eye(3)[:,i]
    basis.append(s.diag(0,V([[0,-z,y],[z,0,-x],[-y,x,0]])))
B1,B2,B3,R1,R2,RotZ=basis
E=[B1,B2,RotZ]
O=[B3,R2,R1]
eps=s.Symbol('eps')
def W(X):
    dt={(i,j,h):tors[i,j,h]+eps*(xi[j]*X[i,h]-xi[h]*X[i,j]) for i,j,h in triples}
    return s.expand(T(dt).diff(eps).subs(eps,0))
we=V([W(X) for X in E])
zero(we-V([4*(qT*w-gT*k),-2*(gT-hT)*l,2*(pT+qT)*l]))
zero(V([W(X) for X in O]))
def K(X,Y,u=xi):
    return s.expand((g.T*(X*Y-Y*X)*diag*u)[0])
def vert(L):
    return V([[K(X,Y) for Y in L] for X in L])
A=P*k-Q*w
Me,Mo=vert(E),vert(O)
zero(V([[K(X,Y) for Y in O] for X in E]))
zero(Me-V([[0,Q*l,-P*l],[-Q*l,0,A],[P*l,-A,0]]))
zero(Mo-V([[0,-A,P*l],[A,0,Q*l],[-P*l,-Q*l,0]]))
zero(Mo.det())
even=Me.row_join(we).col_join((-we.T).row_join(s.zeros(1)))
zero(even.det(method='berkowitz')-(we.dot(V([A,P*l,Q*l])))**2)
print("T derivative, six Lorentz rows, parity split, even determinant and singular odd raw block OK")

U,Vv,Ww=s.symbols('U V W')
u=U*B3+Vv*R2+Ww*R1
# Differentiate the three moving spatial frame directions at the geodesic sphere origin
# by rotating around axis 3 for x and around negative axis 2 for y.
rotors=[RotZ,-R2]
conn=sum((V([K(X,L*u-u*L,s.eye(4)[:,i+2]) for X in O]) for i,L in enumerate(rotors)),s.zeros(3,1))
zero(conn-V([Q*U-P*Vv,P*U-Q*Vv,-2*Q*Ww]))
a,b,t=s.symbols('a b t')
dh=V([[0,0,0,a],[0,0,0,b],[0,0,0,t],[a,b,t,0]])
inv=s.eye(4)-eps*diag*dh/2
metric=V([s.expand((g.T*inv*X*diag*inv.T*xi)[0]).coeff(eps,1) for X in O])
zero(metric-V([-A*b-P*l*t,-A*a-Q*l*t,l*(P*a-Q*b)])/2)
zero(V([Q*l,-P*l,-A]).dot(metric))
zero(Mo*V([-a/2,b/2,0])-metric-V([P*l*t,Q*l*t,0])/2)
print("odd angular derivatives of all three moving axes, metric variation and cancellation OK")

# Differentiate the three contractions again. Test an odd vertical torsion
# n wedge lambda against dphi wedge (metric test)/2 without projecting rows.
def mixed(X,xi,F):
    F=diag*F/2
    jet={(i,j,h):xi[j]*X[i,h]-xi[h]*X[i,j]+eps*(g[j]*F[i,h]-g[h]*F[i,j])
         for i,j,h in triples}
    return s.expand(T(jet).diff(eps).subs(eps,0))
response=mixed(u,xi,dh)
zero(response+2*metric.dot(V([U,Vv,Ww])))
zero(response-a*(A*Vv-P*l*Ww)-b*(A*U+Q*l*Ww)-t*l*(P*U+Q*Vv))
for j in range(2):
    X=(U*B3+Vv*R2,-U*B2+Vv*RotZ)[j]
    for i in range(2):
        test=s.eye(4)[:,i+2]
        zero(mixed(X,test,dh)-t*(P*U+Q*Vv)*(1-i-j))
        zero(mixed(X,test,s.diag(0,0,1,-1))+(P*U+Q*Vv)*int(i!=j))
differs(response-a*(A*Vv+P*l*Ww)-b*(A*U+Q*l*Ww)-t*l*(P*U+Q*Vv))
print("odd Einstein derivative cancellation, tracefree angular response in both directions and sign control OK")

z,c,J,M,X,rFr,p=s.symbols('z c J M X rFr p',nonzero=True)
F=2*r*(M-X)+c*c
S=c*w+J*k
sub={P:z*J,Q:-z*c,qT:c/r**2,gT:-J/r**2}
zp=2*(c*(pT+qT)+J*(gT-hT))
zero(((we.dot(V([A,P*l,Q*l]))-4*z*(S*S-r*r*zp*l*l/4)/r**2)).subs(sub))
zero((-r*r/4*(-2*(M-X)/r+r*r*p/2)).subs(p,12*X/r**3)-r*(M/2-2*X))
dP,dQ,dV,dU,dz=s.symbols('dP dQ dV dU dz')
zero(P*(P*U-Q*Vv)-Q*(Q*U-P*Vv)-(P**2-Q**2)*U)
H=dP-P*dQ/Q-(P**2-Q**2)/r
raw=H.subs({dP:dz*J+z**2*rFr/(2*r),dQ:-dz*c-3*z**2*J*c/r}).subs(sub)
rad={rFr:2*r*(M-X)-6*r*X+6*c**2,J**2:F}
odd=r*(7*M/2-2*X)
zero(s.expand(raw).subs(rad)+2*z**2*odd/r)
differs(s.expand(raw+(P**2-Q**2).subs(sub)/r).subs(rad)+2*z**2*odd/r)
zero(3*F/2-rad[rFr]/4+r*(M-X)-odd)
zero((odd-r*(M/2-2*X))-3*r*M)
N=s.Symbol('N',positive=True)
H2=V([[A,1/(2*r)],[2*z**2*odd/r,A]])
zero(H2.det().subs(sub)-z**2*(S*S-odd/r**2))
# N -> -i r*l in the harmonic symbol above, with scaled second variable N*chi.
zero((A*A-z**2*odd*N**2/r**2).subs(sub).subs(N**2,-r**2*l**2)-z**2*(S*S+odd*l*l))
print("odd secondary with moving coefficients, two simplified angular factors and sign controls OK")

# Metric principal constraint and pure gauge maps on an orthonormal time slice.
# The wave variables are trace-reversed. Choose a spatial Fourier covector of unit length along 1.
pairs=[(i,j) for i in I for j in I if i<=j]
def sym(h):
    return V(4,4,lambda i,j:h[pairs.index(tuple(sorted((i,j))))])
fields=V(s.symbols('u:20'))
H,D=sym(fields[:10]),sym(fields[10:])
imag=s.I
constraints=(-D[:,0]+imag*H[:,1]).col_join(H[:,0]+imag*D[:,1])
C=constraints.jacobian(fields)
wave=s.zeros(10).row_join(s.eye(10)).col_join((-s.eye(10)).row_join(s.zeros(10)))
def flow(m):
    return s.zeros(m).row_join(s.eye(m)).col_join((-s.eye(m)).row_join(s.zeros(m)))
Y=V(s.symbols('Y:8'))
def gauge(y,dy):
    grad=dy.row_join(imag*y).row_join(s.zeros(4,2))
    temp=grad+grad.T-diag*s.trace(diag*grad)
    return V([temp[i,j] for i,j in pairs])
G=gauge(Y[:4,:],Y[4:,:]).col_join(gauge(Y[4:,:],-Y[:4,:])).jacobian(Y)
assert C.rank()==8 and G.rank()==8
zero(C*G)
zero(C*wave-flow(4)*C)
zero(wave*G-G*flow(4))
print("harmonic constraints and pure coordinate waves, exact ranks 8 and 8, intertwining OK")

a0,b0=s.symbols('a0 b0',real=True)
fold=odd.subs(X,M*(1+a0))
zero(fold-r*M*(s.Rational(3,2)-2*a0))
zero(odd.subs(X,M)-3*r*M/2)
L=V([[0,-1/(2*r*b0)],[-2*z*z*odd/(r*b0),0]])
zero(L*L-z*z*odd/(r*r*b0*b0)*s.eye(2))
differs((L*V([1,-2*r*b0*v])-v*V([1,-2*r*b0*v]))[1])
print("null and turn substitutions, analytic growth matrix and off-root control OK")

t0,l0,k0,mu=s.symbols('t0 l0 k0 mu')
kappa=k0-X
Fr=2*r*kappa-6*r*X+6*mu*c*c
F0=2*r*kappa+c*c
O0=r*((s.Rational(1,2)+3*mu)*kappa+3*X/2)
E0=r*(kappa-3*X)/2
raw0=(dP-P*dQ/Q-(P**2-Q**2)/r).subs({dP:dz*J+z**2*Fr/(2*r),dQ:-dz*c-3*mu*z**2*J*c/r}).subs(sub)
zero(s.expand(raw0).subs(J**2,F0)+2*z**2*O0/r)
zero(O0-3*mu*F0/2+Fr/4-r*kappa)
zero((O0-E0).subs(mu,l0*X/(t0+l0*X))-3*r*X*(t0+l0*k0)/(t0+l0*X))
zero(O0.subs(X,k0*(1+a0))-r*k0*(s.Rational(3,2)+(1-3*mu)*a0))
zero(O0.subs(X,k0)-3*r*k0/2)
zero(O0.subs({mu:1,k0:M})-odd)
differs(O0.subs(mu,l0*X/(t0+l0*X))-O0.subs(mu,1))
print("nonzero initial orientation, derivative of c, turn and null factors and stale-profile rejection OK")
