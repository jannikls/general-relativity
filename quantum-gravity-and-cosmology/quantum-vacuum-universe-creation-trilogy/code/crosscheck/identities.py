"""Independent identities. Standalone symbolic calculation."""
import sympy as s
from sympy import diff as d, symbols, Rational as Q
def same(label, *eqs):
    for e in eqs:
        if s.factor(s.cancel(e)) != 0:
            raise ValueError((label,e))
    print("PASS",label,len(eqs))

r,h,w,k,p,u,V=symbols('r h w k p u V',nonzero=True)
# w=r_l, u=phi_l. Substitute Hamiltonian and momentum rows in d_l mu.
density=V+(p*p+u*u)/2
wl=(1-w*w+h*h)/(2*r)+k*h-r*density/2
hl=w*k-r*p*u/2
mu=r*(1-w*w+h*h)/2
E=density-h*p*u/w
same('constraint elimination',(d(mu,r)*w+d(mu,w)*wl+d(mu,h)*hl)/w-r*r*E/2,
 E-V-((p-h*u/w)**2+(w*w-h*h)*(u/w)**2)/2,
 (w*E*r-w*(1-w*w+h*h)/r)/(2*h)-(-r*p*u/2+w*(r*density-(1-w*w+h*h)/r)/(2*h)))
F,P=symbols('F P')
same('Jordan time row', (F*P-(F-1)**2/4-P).subs(F,1+4*P))
t,y=symbols('t y')
l=s.Function('l')(t)
A=s.Function('A')
def flux(a,x):return d(a,x)**2-d(a*a,x,2)/6
same('label tensor',flux(A(l),t)-flux(A(y),y).subs(y,l)*d(l,t)**2+d(A(y)**2,y).subs(y,l)*d(l,t,2)/6)
# Defect at a nonlinear reparametrization, independent of the logarithmic shift
assert (flux(l**2,t)-flux(y**2,y).subs(y,l)*d(l,t)**2).subs(l,t*t).doit().subs(t,1)==-Q(4,3)
x,b,z=symbols('x b z',positive=True)
same('radial primitives',d(r**2/(2*b*(r+b)**2),r)-r/(b+r)**3,
     d(r**3/(3*b*(r+b)**3),r)-r*r/(b+r)**4,
     d(2*s.atan(s.sqrt(y-1)),y)-1/(y*s.sqrt(y-1)))
# Spherical and nonspherical optical equations, including boundary term.
a,c,j,f,g,theta,Ric=symbols('a c j f g theta Ric')
B=s.Matrix([[a+c,j],[j,a-c]])
same('trace and optical square',s.trace(B*B)-2*a*a-2*(c*c+j*j),
     2*f*g*theta+f*f*(-theta**2/2-Ric)+f*f*Ric-2*g**2+(f*theta-2*g)**2/2)
rho=s.Function('radius')(t)
same('weighted affine impulse',d(2*d(rho,t)/rho,t)+2*(d(rho,t)/rho)**2-2*d(rho,t,2)/rho)
def moment(q):
    return s.integrate(q**2,(x,-1,1))
q=(1-x**2)**5
same('sampler moments',moment(d(q,x,2))/moment(q)-95,moment(d(q,x))/moment(q)-Q(35,6),
     s.integrate(q,(x,-1,1))**2/moment(q)-Q(4199,4158))
h0=s.Function('weight')
prod=h0(t+x/2)*h0(t-x/2)
same('midpoint',8*d(prod,x,4).subs(x,0).doit()-h0(t)*d(h0(t),t,4)+4*d(h0(t),t)*d(h0(t),t,3)-3*d(h0(t),t,2)**2)
# Curvature potential and exact thermal cancellation before division.
a,r,z,H,T,U,R,C=symbols('a r z H T U R C')
D=r*r-2*r+a*a; G=r*r+a*a
same('radial potential',(D+r*d(D,r))*G-3*r*r*D-2*r*(r*r-a*a)-a*a*D)
# |Ai|^2=1+U, |Bi|^2=U, |reflection|^2=R, mixed real part C.
raw=(1-R)*(1+U)+((1+z*z)*(R*(1+U)+U)+4*z*C)/(1-z*z)-(1+H*H)/(1-H*H)
same('thermal complete square',raw-2*((U+z*z*R*(1+U)+2*z*C)/(1-z*z)-H*H/(1-H*H)))
x,q,c,u,v,dt=symbols('x q c u v dt')
# c=scale factor, u=c', v=1-hJ. d/dt(c v)=u v-h/c.
same('conformal acceleration',q*c*v-u*h/c**2+h*u/c**2-q*c*v,
     (u**2+q*c*c)*c*c-c*c*u*u-q*c**4)
# Four independent limiting packet gradients evaluated with V=w.
packet=s.Matrix([[Q(1,5),0,-2,0],[Q(1,5),0,2,0],[Q(1,5),0,0,-2],[x,Q(1,50),u,v]])
assert abs(packet.det())==Q(4,125)
print('PASS packet gradient determinant',packet.det())
same('twisted Casimir coefficient',-Q(4,3)*(Q(1,6)**2*Q(5,6)**2-Q(1,30))-Q(91,4860))
# Algebraic separation of a terminal test from a prefix bound.
assert Q(999,1000)-Q(400,999)-Q(2,5)>Q(198,1000)
print('PASS strict coefficient and nonlinear-label negative control')

# Coefficients of the geometry from the inverse metric, independent of any PDE input.
def connection(coords,metric,inv):
    size=len(coords)
    def value(i,j,k):
        return s.cancel(sum(inv[i,l]*(d(metric[l,k],coords[j])+d(metric[l,j],coords[k])
                        -d(metric[j,k],coords[l])) for l in range(size))/2)
    return [[[value(i,j,k) for k in range(size)] for j in range(size)] for i in range(size)]
def ric(coords,G,i,j):
    n=len(coords)
    A=sum(d(G[k][i][j],coords[k])-d(G[k][k][i],coords[j]) for k in range(n))
    B=sum(G[k][k][l]*G[l][i][j]-G[k][j][l]*G[l][i][k] for k in range(n) for l in range(n))
    return s.cancel(A+B)

tau,r,X,az=symbols('tau r X az')
coords=tau,r,X,az
b=s.Function('b')(tau,r)
g=s.Function('g')(tau,r)
psi=s.Function('psi')(tau,r)
m=s.diag(-b*g,0,r**2/(1-X**2),r**2*(1-X**2))
m[0,1]=m[1,0]=-g
G=connection(coords,m,m.inv())
mass=r*(1-b/g)/2
same('spherical Ricci rows',
     ric(coords,G,1,1)-2*d(g,r)/(r*g),
     (1-X**2)*ric(coords,G,2,2)-1+d(r*b,r)/g,
     ric(coords,G,0,0)-b*ric(coords,G,0,1)+2*g*d(mass,tau)/r**2)
H=d(r*psi,r)
same('wave transport',
    d(-r**2*d(psi,r),tau)+d(r**2*(b*d(psi,r)-d(psi,tau)),r)
       +2*r*(d(H,tau)-b*d(H,r)/2-d(b,r)*(H-psi)/2))
# Autocorrelation polynomial integrated over a moving domain then divided by x.
u,x=symbols('u x')
q=(1-u**2)**5
pol=s.Poly(q*q.subs(u,u+x),u)
corr=sum(a*((1-x)**(i+1)-(-1)**(i+1))/Q(i+1) for (i,),a in pol.terms())
corr=s.Poly(corr/s.integrate(q**2,(u,-1,1)),x)
same('quintic finite part',corr.nth(0)-1,
     sum(a*2**i/Q(i) for (i,),a in corr.terms() if i)+Q(11913079,7759752))

# Constraint propagation without division by the sign-changing outgoing derivative.
r,D,K,m,q,T,F,Fp,a1,a2,a3=symbols('r D K m q T F Fp a1 a2 a3')
C=m/r
L=K*(1-C)
urows={K:-K*q**2/(D*r), T:-L*q/r-D*K*r*Fp/2,
       r:a1-D, m:a3-D*F*r*r-(1-C)*q*q/D, F:Fp*q/r}
zrows={r:L, D:D*K*(C-F*r*r)/r, m:T*T/K+F*r*r*L, q:D*T/r-D*K*r*Fp/2, F:Fp*(a2+T/r)}
def along(expr,rows):
    return sum(d(expr,j)*v for j,v in rows.items())
a1z=along(L,urows)+zrows[D]
a2u=along(q/r,zrows)-along(T/r,urows)
a3z=along(zrows[m],urows)+along(D*F*r*r+(1-C)*q*q/D,zrows)
same('double null constraint propagation',a1z-K*(C*a1-a3)/r,
     a2u-T*a1/r**2, a3z-2*F*r*L*a1-F*r**2*a1z-D*Fp*r**2*a2)

# Outgoing Kerr in x=cos(theta). Form G and Ric with arbitrary mass and spin.
a,M=symbols('a M')
A=r*r+a*a
S=1-X**2
sigma=A-a*a*S
l=s.Matrix([1,0,0,-a*S])
k=s.diag(-1,0,sigma/S,A*S)+2*M*r/sigma*l*l.T
k[0,1]=k[1,0]=-1
k[1,3]=k[3,1]=a*S
inv=s.Matrix([[a*a*S,-A,0,a],[-A,A-2*M*r,0,-a],[0,0,S,0],[a,-a,0,1/S]])/sigma
same('Kerr inverse',*(k*inv-s.eye(4)))
G=connection(coords,k,inv)
same('vacuum Kerr Ricci',*(ric(coords,G,i,j) for i in range(4) for j in range(i,4)))
def component(i,j,a,b):
    def up(p):
        return d(G[p][b][j],coords[a])-d(G[p][a][j],coords[b])+sum(
            G[p][a][t]*G[t][b][j]-G[p][b][t]*G[t][a][j] for t in range(4))
    return s.factor(sum(k[i,p]*up(p) for p in range(4))).subs(X,1)
same('axial Kerr curvature',
    component(0,1,0,1)**2-(2*M*r*(r*r-3*a*a)/A**3)**2,
    (component(0,1,2,3)/A)**2-(2*M*a*(3*r*r-a*a)/A**3)**2)
