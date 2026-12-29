if not __debug__: raise SystemExit("Unoptimized Python required")
import sympy as s
d=s.symbols('d:5');t=s.symbols('t:3');L=s.Symbol('L')
Y,Y1,Y2,Y3,Y4=d;T,T1,T2=t
def diff(f):return sum(u*f.diff(v) for u,v in zip(d[1:]+t[1:],d[:-1]+t[:-1]))
A=L-Y2/2+3*T1; B=Y1-2*T
def row(r):
 u,v,p,q=r
 return [s.expand(diff(u)-Y4*q/2/Y),s.expand(diff(v)+u+4*T2*q/Y),s.expand(diff(p)+v+(L+Y2/2-T1)*q/Y),s.expand(diff(q)+p-(2*T+Y1)*q/Y)]
def step(r):return [s.cancel(x+2*T*y/Y) for x,y in zip(row(r),r)]
r=[-Y*Y4/2,4*T2*Y,Y*(L+Y2/2-T1),-Y*(2*T+Y1)]
# Y jet entries are derivatives, not Taylor coefficients.
def check(f):
    if s.cancel(s.together(f))!=0: raise ValueError(f)
y,y1,y2,y3,y4=s.symbols('y:5')
def deriv(f):
    return diff(f)+sum(b*f.diff(a) for a,b in zip([y,y1,y2,y3],[y1,y2,y3,y4]))
P=Y*y2-A*y-B*y1
check(deriv(P)-Y*y3-2*T*y2+diff(A)*y+(A+diff(B))*y1)
check(deriv(deriv(P))-Y*y4+sum(c*w for c,w in zip(r,[y,y1,y2,y3]))/Y)
# X=e^F y'', Z=Y X'; residual and reconstruction.
check(deriv(Y*y3+T*y2)+T/Y*(Y*y3+T*y2)-(T*T/Y+L+Y2/2)*y2-4*T2*y1+Y4*y/2-deriv(deriv(P)))
G=s.Matrix([[A,B],[diff(A),A+diff(B)]])
J=s.Matrix([[Y,0],[T,1]])
W=G.adjugate()*J
assert (G*W-G.det()*J).applyfunc(s.expand)==s.zeros(2)
r2=step(step(r))
for coeff in r2:
    assert s.denom(s.cancel(coeff)) in [1,2,4]
c0,c1,c2,c3=r2
check(c3)
Xrow=(s.Matrix([[c0,c1]])*W+s.Matrix([[c2,0]])*G.det()).applyfunc(s.expand)
def degree(e):
    h=s.Symbol("h")
    return s.degree(s.expand(e.subs({L:L*h*h,**{v:h*v for v in t}})),h)
assert degree(G.det()-L**2)<=3
assert degree(Xrow[0]-L**2*G.det())<=7 and degree(Xrow[1])<=5
res=s.Matrix([[-Y4/2,4*T2]])*W
assert degree(res[0])<=4 and degree(res[1])<=3
# Boundary traces and determinant at leading order.
b,M,w,j,a,la=s.symbols('b M w j a la',real=True)
v,h=s.symbols('v h')
subs=dict(zip(d+t+(L,),(1,0,2*b,-12*M,24*a*a,-s.I*w,0,2*s.I*a*j,la+b)))
iv=s.Matrix([v,h+s.I*w*v])
trace=(J.inv()*G).subs(subs)*iv
X0=la-2*w*w
B0=2*w
C0=6*a*j+2*b*w+2*la*w-2*w**3
check(trace[0]-X0*v-s.I*B0*h)
check(trace[1]-(6*M+s.I*C0)*v-(X0+2*b)*h)
check(X0**2+B0*(C0-6*a*j-2*b*w)-la**2)
# General change of unknown U=c X + d Z. dot = Y partial_z.
c,e,cp,ep,cpp,epp,alpha,beta,Q,Qp=s.symbols('c e cp ep cpp epp alpha beta Q Qp')
H=s.Matrix([[c,e],[Y*cp+e*Q,c+Y*ep+Y*beta*e]])
D=s.Matrix([[0,1],[Q,Y*beta]])
def dz(f):
    return diff(f)+sum(f.diff(i)*j for i,j in [(c,cp),(e,ep),(cp,cpp),(ep,epp),(Q,Qp),(beta,alpha)])
out=((Y*H.applyfunc(dz)+H*D)*H.adjugate()).applyfunc(s.expand)
assert out[0,0]==0
check(out[0,1]-H.det())
check(out[1,1]-Y*(dz(H.det())+beta*H.det()))
check((out[1,0]-Q*H.det()).subs(Y,0))
# Energy current in divergence form, including complex integrating factor.
mu,mup,V,U,Up,Upp,Vbar,Ub,Upb=s.symbols('mu mup V U Up Upp Vbar Ub Upb')
check(mup*Ub*Y*Up+mu*Upb*Y*Up+mu*Ub*(Y1*Up+Y*Upp)
      -mu*Y*Upb*Up-mu*V*U*Ub- mu*Ub*(Y*Upp+(Y1-Y*beta)*Up-V*U)
      -Y*(mup+beta*mu)*Ub*Up)
print('half transforms, reconstruction, symmetrised gauge, infinity and divergence current OK')
# Check the order of every coefficient after clearing the gauge determinant.
def weight(f):
    var=s.Symbol('scale')
    sub={c:1+c/var,cp:cp/var,cpp:cpp/var,e:e/var**3,ep:ep/var**3,
         epp:epp/var**3,alpha:alpha/var,beta:beta/var,Q:Q*var**2,Qp:Qp*var**2}
    n,d=s.cancel(f.subs(sub)).as_numer_denom()
    return s.degree(n,var)-s.degree(d,var)
assert weight(H.det()-1)<=-1 and weight(dz(H.det()))<=-1
assert weight(s.cancel((out[1,0]-Q*H.det())/Y))<=-1
p,B,C,D,h=s.symbols('p B C D h',real=True)
# Rows of the two boundary residuals in (value, derivative / N).
def bc(sign):
    return [sign*s.I*C-h*p,sign*D-h*s.I*B]
check(s.Matrix([bc(1),bc(-1)]).det()-2*h*(p*D+B*C))
# WKB Riccati equation and limiting horizon equation.
sig,k,k1,g,nu,rho,n=s.symbols('sig k k1 g nu rho n')
for spin in [-2,2]:
    check((-s.I*k+spin*Y1/2)**2-(-(k**2)+spin**2*Y1**2/4-s.I*spin*k*Y1))
    check((s.I*k+spin*g/2)**2+(k-s.I*spin*g/2)**2)
    check((T+spin*Y1/2)**2-2*spin*T1*Y-3*Y*Y2/2+L*Y-
          (-k*k+s.I*spin*(-k*Y1+2*k1*Y)+Y1**2-3*Y*Y2/2+L*Y)
          .subs({k:s.I*T,k1:s.I*T1}))
check((n+rho)**2-rho**2-n*(n+2*rho))
f,fp,fpp,hp=s.symbols('f fp fpp hp')
check((fpp+2*h*fp+(hp+h*h+V)*f)-(fpp+h*fp+hp*f+h*(fp+h*f)+V*f))
print('weighted degrees, boundary pencil, horizon and Riccati identities OK')
# All-frequency endpoint correction W = X - chi v, chi=6 M z Y^2.
z=s.Symbol('z')
Ypoly=1+b*z*z-2*M*z**3+a*a*z**4
chi=6*M*z*Ypoly**2
check(chi.subs(z,0))
check(chi.diff(z).subs(z,0)-6*M)
h=s.Symbol("h")
check(trace[0]-trace[0].xreplace({s.I:-s.I,h:-h}))
check(trace[1]+trace[1].xreplace({s.I:-s.I,h:-h})-12*M*v)
chi0,chi1,chi2,vs,vs1,vs2,xs,xs1,xs2,Rhs=s.symbols('chi0 chi1 chi2 vs vs1 vs2 xs xs1 xs2 Rhs')
check(Y*(xs2-chi2*vs-2*chi1*vs1-chi0*vs2)+Y1*(xs1-chi1*vs-chi0*vs1)+V*(xs-chi0*vs)
      -(Y*xs2+Y1*xs1+V*xs)+chi0*(Y*vs2+Y1*vs1+V*vs)+(Y1*chi1+Y*chi2)*vs+2*Y*chi1*vs1)
print('all-frequency polynomial trace correction, exact zero paired flux OK')
# generic Taylor polynomial at z, with derivative jets
z=s.symbols('z')
D=sum(w*z**i/s.factorial(i) for i,w in enumerate(d))
K=sum(w*z**i/s.factorial(i) for i,w in enumerate(t))
def pminus(f):
    return s.expand(D*f.diff(z,2)+(2*K-D.diff(z))*f.diff(z)+(D.diff(z,2)/2-3*K.diff(z)-L)*f)
Cstar=s.expand(s.Matrix([[pminus(z**j).coeff(z,i) for j in range(4)] for i in range(4)]).det(method='berkowitz'))
assert degree(Cstar-L**4)<=6
den=s.expand(G.det())
def flip(f):
    return f.xreplace({w:-w for w in t})
R,S1=Xrow
Qnum=s.expand((T**2+Y*(L+Y2/2))*den+Y*res[0])
L0=s.expand(Y*(diff(R)*den-R*diff(den))+S1*Qnum)
L1=s.expand(R*den+Y*(diff(S1)*den-S1*diff(den))+S1*Y*res[1])
def poly(e):return s.Poly(e,L,*d,*t,domain=s.QQ)
assert poly(flip(R))*poly(R)*poly(den)+poly(flip(S1))*poly(L0)==poly(Cstar)*poly(flip(den))*poly(den)**2
assert (poly(flip(R))*poly(S1)*poly(den)+poly(flip(S1))*poly(L1)).is_zero
print('exact composition of induced half maps = radial determinant OK')
assert (poly(flip(L0))*poly(R)*poly(den)+poly(flip(L1))*poly(L0)).is_zero
assert poly(flip(L0))*poly(S1)*poly(den)+poly(flip(L1))*poly(L1)==poly(Cstar)*poly(flip(den))**2*poly(den)**2
print('both rows of the half-map composition verified')
