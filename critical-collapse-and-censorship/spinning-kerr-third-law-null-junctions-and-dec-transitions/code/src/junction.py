"""Local Kerr / extremal Kerr stationary shell. Exact checks over rational function fields."""
if not __debug__:
    raise RuntimeError("Enable assertions (no -O, -OO or PYTHONOPTIMIZE)")
import sympy as s
r,y,m,A,P,c,u,v,dr,dy,dt=s.symbols('r y m A P c u v dr dy dt',nonzero=True)
def check(name,expr):
    print('checking',name,flush=True)
    rem=s.cancel(s.together(expr).as_numer_denom()[0])
    assert rem==0,(name,s.factor(rem))
    print("PASS",name)
S=r**2+y**2; R=r**2-2*m*r+A; D=A-y**2; F=(D-R)/S
delta=(c**2-1)*P**2
def ambient(r,y,m,A):
    S=r**2+y**2; R=r**2-2*m*r+A; D=A-y**2
    T=s.Matrix([1,0,0,y*y]); Z=s.Matrix([1,0,0,-r*r])
    return s.diag(0,S/R,S/D,0)-R/S*T*T.T+D/S*Z*Z.T
def exact_patch(r,y,m,A,P,u,v):
    S=r**2+y**2; R=r**2-2*m*r+A; D=A-y**2; F=(D-R)/S
    G=ambient(r,y,m,A)
    k=s.Matrix([P*(r**2/R+y**2/D),u,v,P*(1/R-1/D)])/S
    p=s.Matrix([0,u/R,v/D,-P])
    for n,z in enumerate(G*k-p):check('metric dual '+str(n),z)
    check('null Hamiltonian',S*(p.T*k)[0]-(u*u-P**2)/R-(v*v+P**2)/D)
    ds=(u/R*dr+v/D*dy)/P
    H=(y*y-D/F)*ds
    X=s.Matrix([dt,dr,dy,ds])
    residual=(X.T*G*X)[0]-F*(dt+H)**2-(v*dr-u*dy)**2/(F*P**2)
    num=s.together(residual).as_numer_denom()[0]
    check('entire pullback modulo two quadratics',s.rem(s.rem(num,u*u-P*P+R,u),v*v-D+P*P,v))
    check('dragged covector',p.dot(X))
    check('stationary norm',G[0,0]-F)
    return H
H=exact_patch(r,y,m,A,P,u,v)
RR=(c*r)**2-2*c*m*c*r+c**2*(A+delta); DD=c**2*(A+delta)-(c*y)**2
check('second radial equation',(c**4*P)**2-c**4*RR-c**6*(P**2-R))
check('second polar equation',c**4*DD-(c**4*P)**2-c**6*(D-P**2))
check('same stationary norm',(DD-RR)/(c**2*S)-F)
check('same rank one term',(c**3*v*c*dr-c**3*u*c*dy)/(c**4*P)-(v*dr-u*dy)/P)
H2=((c*y)**2-DD/F)*(u*dr/(c**2*(R+delta))+v*dy/(c**2*(D+delta)))/P
L=delta/P*(r*r*u*dr/(R*(R+delta))-y*y*v*dy/(D*(D+delta)))
check('integrable time adjustment H2-H1',H2-H-L)
# F as a spacetime scalar in each chart
Fr=F.diff(r); Fy=F.diff(y)
N1=(R*Fr**2+D*Fy**2)/S
N2=(RR*Fr**2+DD*Fy**2)/(c**4*S)
check('norm jump',N2-N1-(1-c*c)*( (R-P**2)*Fr**2+(D-P**2)*Fy**2)/(c*c*S))
values={m:1,A:s.Rational(13,16),P:s.Rational(1,4),c:2,r:s.Rational(47,32),y:s.Rational(1,2)}
check('target extremal',(c**2*(A+delta)-(c*m)**2).subs(values))
for label,val in [('R',R),('D',D),('F',F),('u^2',P**2-R),('v^2',D-P**2),('R2',RR),('D2',DD),('gradF2-gradF1',N2-N1)]:
    z=val.subs(values)
    print(label,z)
    assert z!=0 and (label.startswith('grad') or z>0)
    if label.startswith("grad"):
        assert z==-s.Rational(3271279393112064,91009057767790625)
assert Fr.subs(values)<0 and Fy.subs(values)<0
print('kF<0, transverse derivative jump nonzero. PASS')
# Radical-free geodesic scale equations
E,B,K,C=s.symbols('E B K C')
check('axial separation',(2*A*E-K)**2-4*E*(A*A*E-A*K)-K*K)
w=r+s.I*y
Z=r-s.I*y
check('Mino eliminant',(2*E*r**3+B*r+m*K+s.I*(-2*E*y**3+B*y))/w-
      ((E*(r**2-y**2)+B)*S+2*m*K*r)/S - (E*Z**2-m*K/Z))
# Horizon curvature and local twist
R0=s.symbols('R0',positive=True)
x=s.symbols('x')
h=(R0**2+A)*(1-x*x)/(R0**2+A*x*x)
check('horizon Gauss curvature',-h.diff(x,2)/(2*(R0**2+A))-(R0**2+A)*(R0**2-3*A*x*x)/(R0**2+A*x*x)**3)
check('principal Frobenius coefficient',(y*y).diff(y)-2*y)
