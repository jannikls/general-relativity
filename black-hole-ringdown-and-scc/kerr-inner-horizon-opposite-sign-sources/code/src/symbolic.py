"""Independent checks in rational functions. No metric field equations hidden in the jets."""
import sympy as s
def check(label, z):
    if isinstance(z,s.MatrixBase): ok=all(s.cancel(u)==0 for u in z)
    else: ok=s.cancel(z)==0
    assert ok,label
    print('PASS',label)
e,a,b,w,k,u,v,x,y,lam=s.symbols('e a b w k u v x y lam')
H=s.Matrix([[a,b],[b,-a]])
p,j,q=s.symbols('p j q')
K=s.Matrix([[p,j],[j,q]])
I=s.eye(2)
Q=s.trace(H*H)
area=K.trace()/2-Q/4
D=(I+e*H+e**2*K).det()
check('two-jet determinant',D-1-2*e**2*area-e**3*(a*(q-p)-2*b*j)-e**4*K.det())
check('log area',s.diff(s.log(D),e,2).subs(e,0)/4-area)
check('twist, including response',s.diff(w/D,e,2).subs(e,0)/2+2*w*area)
t,S=s.symbols('t S')
B=I*t/2+H+s.Matrix([[0,w],[-w,0]])
check('optical trace',(B*B).trace()-t*t/2-Q+2*w*w)
q1,q2,k1,k2=s.symbols('q1 q2 k1 k2')
raw=S-(q2+t*q1)/4-w*Q/2
resp=-k2-t*k1-w*K.trace()
check('Ricci coefficient with twist',resp-raw+(k2-q2/4)+t*(k1-q1/4)+S+2*w*area)
# Lie derivative, two arbitrary polarizations. Evaluate quadratic Ricci from connection jets.
X=[u,v,x,y]
A,C=[s.Function(z)(v) for z in ['A','C']]
eta=s.zeros(4);eta[0,1]=eta[1,0]=-1;eta[2:,2:]=I
H=s.Matrix([[A,C],[C,-A]])
xy=s.Matrix([x,y])
xi=s.Matrix([-(xy.T*H.diff(v)*xy)[0]/4,0,*(-H*xy/2)])
def Lie(g):
 return s.Matrix(4,4,lambda i,j:sum(xi[r]*s.diff(g[i,j],X[r])+g[i,r]*s.diff(xi[r],X[j])+g[r,j]*s.diff(xi[r],X[i]) for r in range(4)))
h=s.zeros(4);h[2:,2:]=H
L=Lie(eta)
f=s.zeros(4);f[1,1]=(xy.T*H.diff(v,2)*xy)[0]/2
check('null Fermi profile',h+L-f)
def jets(g):
 def G(i,j,l):
  return sum(eta[i,r]*(g[r,j].diff(X[l])+g[r,l].diff(X[j])-g[j,l].diff(X[r])) for r in range(4))/2
 def G2(i,j,l):
  return -sum((eta*g)[i,r]*G(r,j,l) for r in range(4))
 def d(T):
  return sum(T(i,1,1).diff(X[i])-T(i,1,i).diff(v) for i in range(4))
 B=d(G2)+sum(G(i,i,j)*G(j,1,1)-G(i,1,j)*G(j,1,i) for i in range(4) for j in range(4))
 return d(G),B
hL=h+lam*L
E,R=jets(hL)
check('linear vacuum',E)
check('two polarization gauge family',R-(1-lam)*(A*A.diff(v,2)+C*C.diff(v,2))-(1-lam)**2*(A.diff(v)**2+C.diff(v)**2)/2)
E2,_=jets(lam*Lie(h)+lam**2*Lie(L)/2)
check('pullback compensation',E2+R-R.subs(lam,0))
for i in [2,3]:
 for n in [2,3]:
  tidal=(hL[i,1].diff(v,X[n])+hL[n,1].diff(v,X[i])-hL[i,n].diff(v,2)-hL[1,1].diff(X[i],X[n]))/2
  check('tidal invariance '+str((i,n)),tidal+H[i-2,n-2].diff(v,2)/2)
check('HW current',k*v*A.diff(v)**2-A*(k*v*A.diff(v)).diff(v)-2*k*v*A.diff(v)**2+(k*v*A*A.diff(v)).diff(v))
# Exterior ODE, independent of the angular eigenvalue.
d,r,m,Q,om,T=s.symbols('d r m Q om T',nonzero=True)
R=1+d
Delta=(r-1)**2-d**2
K=(r**2+1-d**2)*om-m*a
ld=(2*Delta.diff(r)-s.I*K)/Delta
check('radial H derivative',2*Delta*ld-Delta.diff(r)-(3*Delta.diff(r)-2*s.I*K))
pot=(K**2+2*s.I*Delta.diff(r)*K)/Delta-8*s.I*om*r-Q+2
check('radial H potential',Delta*(ld.diff(r)+ld**2)-Delta.diff(r)*ld+pot-(6-Q-10*s.I*om*r))
L=2*s.I*d*om
aa=6-4*s.I*R*om
bb=-2*om*(2*R*om-m*a)-3*L
cc=6-Q-10*s.I*R*om
check('vertical quadratic',-om**2*Delta.subs(r,R+s.I*T/om)-T*(T-L))
check('vertical drift',-s.I*om*(3*Delta.diff(r)-2*s.I*K).subs(r,R+s.I*T/om)-(2*T**2+aa*T+bb))
check('vertical zeroth',(6-Q-10*s.I*om*r).subs(r,R+s.I*T/om)-(10*T+cc))
D=T*(T-L)
F=s.Function('F')(T)
fun=F/T**5
op=T**5*(D*fun.diff(T,2)+(2*T**2+aa*T+bb)*fun.diff(T)+(10*T+cc)*fun)
drift=2*T**2+(aa-10)*T+bb+10*L
P=cc-5*aa+30
J=-5*bb-30*L
check('limiting amplitude',op-D*F.diff(T,2)-drift*F.diff(T)-(P+J/T)*F)
Y,Z=[s.Function(v)(T) for v in ['Y','Z']]
check('adjoint residual',(Y*F+Z*D*F.diff(T)).diff(T)-Z*op-(Y.diff(T)-Z*(P+J/T))*F-(Y+Z.diff(T)*D+Z*(D.diff(T)-drift))*F.diff(T))
g,K,z=s.symbols('g K z')
check('transmission from Wronskian',K*(g**2+4*K**2)*(4+4*K**2/g**2)/(4*om**3*g**2*(4*om**2*z/(g**4*om**10)))-K*(g**2+4*K**2)*(g**2+K**2)*om**5/(4*z))
# The vertical comparison, expanded from the contour potential at theta=pi/2-i*v.
spin,az,tau,wt,E,y=s.symbols('s az tau wt E y', nonzero=True)
ch=(y+1/y)/2
sh=(y-1/y)/2
ct=1/ch
ht=sh/ch
ii=s.I*tau
rr=1+s.I*d*sh
sig=(2*wt-az)/d
sep=E+(1-d**2)*wt**2-2*az*wt
# tau=1 gives the +2 solution. For the other leg conjugate all i in the reduced expression.
for st,tt in [(2,1),(-2,-1)]:
 kr=(rr**2+1-d**2)*wt-az
 rawP=((kr-s.I*st*(rr-1))**2+d**2/4)/(d*ch)**2-4*s.I*st*wt*rr+sep+s.Rational(1,4)-4
 if tt==-1:rawP=rawP.xreplace({s.I:-s.I})
 redP=E+s.Rational(1,4)+(1-d**2-4-4*ht**2)*wt**2+(wt*d*ch)**2
 redP+=(sig**2-s.Rational(15,4))*ct**2+2*st*wt*d*sh+2*st*sig*ct*ht
 redP+=tt*s.I*(4*wt*sig*ct*ht-4*wt**2*d*sh-4*st*wt*ct**2)
 check('continued vertical potential '+str(st),rawP-redP)
n,c,z,ss=s.symbols('n c z ss',positive=True)
logD=-z-ss-s.Rational(1,2)-n*c/(z+c)
check('vertical supersolution quotient',logD**2+z*logD.diff(z)-z*z-2*ss*z-
      (ss+s.Rational(1,2)+n*c/(z+c))**2-2*z*n*c/(z+c)-n*c*z/(z+c)**2)
ex,MM=s.symbols('ex MM',positive=True)
Ga=(ex-1)/(ex+MM)
Ref=1-Ga
zz=1/(ex*Ref)
check('ordinary crossing',Ga/(1-zz)-Ga-1/MM)
check('reversed crossing',-Ga/(1-ex*Ref)-1/MM)
check('reversed triangle',Ref*(1-ex)/(1-ex*Ref)-1-1/MM)
check('ordinary triangle',(1-1/ex)/(1-zz)-1-1/MM)
