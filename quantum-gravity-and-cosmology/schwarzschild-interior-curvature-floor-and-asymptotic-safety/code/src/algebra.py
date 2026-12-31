"""Independent metric-jet contraction in ingoing coordinates + exact reductions."""
import sympy as s
import itertools
from functools import lru_cache
r,v,x,phi,a,b,d,e,m=s.symbols('r v x phi a b d e m')
def equal(name,lhs,rhs):
    z=s.factor(lhs-rhs)
    if z!=0: raise ValueError((name,z))
    print(name,'ok')
def curvature(spin):
    z=(v,r,x,phi)
    S=r**2+a**2*x**2
    P=1-x**2
    T=b*r**2/S
    g=s.Matrix([[T-1,1,0,-a*P*T],[1,0,0,-a*P],[0,0,S/P,0],
              [-a*P*T,-a*P,0,P*(r**2+a**2+a**2*P*T)]])
    if not spin:g=g.subs(a,0)
    bv,brv,bvv=s.symbols('bv brv bvv')
    if spin:bv=brv=bvv=0
    def D(f,i):
        return s.diff(f,z[i])+s.diff(f,b)*[bv,d,0,0][i]+s.diff(f,d)*[brv,e,0,0][i]+(s.diff(f,bv)*[bvv,brv,0,0][i] if not spin else 0)
    inv=s.simplify(g.subs(x,0).inv())
    ran=range(4)
    @lru_cache(None)
    def dd(i,j,k,l):
        return D(D(g[i,j],k),l).subs(x,0)
    @lru_cache(None)
    def Gamma(i,j,k):
        return ((D(g[i,k],j)+D(g[i,j],k)-D(g[j,k],i))/2).subs(x,0)
    @lru_cache(None)
    def R(i,j,k,l):
        if i==j or k==l:return s.S.Zero
        val=(dd(i,l,j,k)+dd(j,k,i,l)-dd(i,k,j,l)-dd(j,l,i,k))/2
        val+=sum(inv[o,p]*(Gamma(o,j,k)*Gamma(p,i,l)-Gamma(o,j,l)*Gamma(p,i,k)) for o in ran for p in ran if inv[o,p]!=0)
        return s.factor(val)
    pairs=list(itertools.combinations(ran,2))
    wedge=s.Matrix([[s.factor(inv[i,k]*inv[j,l]-inv[i,l]*inv[j,k]) for k,l in pairs] for i,j in pairs])
    R2=s.Matrix([[R(i,j,k,l) for k,l in pairs] for i,j in pairs])
    A=(wedge*R2).applyfunc(s.factor)
    K=4*sum(A[i,j]*A[j,i] for i in range(6) for j in range(6))
    pre='Kerr m(r)' if spin else 'Vaidya b(v,r)'
    equal(pre+' K',K,e**2+4*d**2/r**2+4*b**2/r**4)
    Ric=s.Matrix(4,4,lambda j,l:s.factor(sum(inv[i,k]*R(i,j,k,l) for i in ran for k in ran)))
    sc=s.factor((inv*Ric).trace())
    equal(pre+' Ricci scalar',sc,e+4*d/r+2*b/r**2)
    if not spin:
        C=R(0,1,0,1)+Ric[0,1]-sc/6
        equal('Weyl binormal',C,-(e-2*d/r+2*b/r**2)/6)
        equal('Misner-Sharp derivative',(inv*Ric)[0,0]-sc/2,-(b+r*d)/r**2)
    if spin:
        equal('vacuum equator',K.subs({b:2*m/r,d:-2*m/r**2,e:4*m/r**3}),48*m**2/r**6)
curvature(False)
curvature(True)
# Power-series coefficients of corrected DSZ, all multiplied by pi^2.
A=-s.S.Half;B=s.Rational(1,6)
T=-5*(6*A*r+r-6)*((18*A*A+9*A-2)*r*r-18*(8*A+1)*r+126)/6912
V=-5*(6*A*r+r-6)*((3*A+2)*r-3)*((6*A-1)*r-6)/6912
C=-((6*B-1)*r-6)*(B*(6*B-1)*r**2+(10-48*B)*r+42)/2304
D=-((6*B-1)*r-6)*(B*(54*B**2-3*B-1)*r**3+(270*B**2+42*B-35)*r**2-39*(18*B+1)*r+378)/4608
E=-(B*r-1)*((6*B-1)*r-6)**2/2304
F=(B*r-1)*((6*B-1)*r-6)**2*((9*B+5)*r-9)/4608
equal('TT corrected',T+V,5*(r+3)*(144+63*r-4*r*r)/3456)
equal('TT derivative',V,5*(6-r)*(r+3)*(2*r+3)/3456)
equal('scalar 1',C+E,(r+48)/384)
equal('scalar 2',D+F,(216-102*r-7*r*r)/384)
equal('scalar derivative',F,(6-r)*(18-13*r)/1536)
h,t,q=s.symbols('h t q')
J=r/2+3; K=3-5*r/2; L=(3*r/2-3)**2
den=3*h+J*t; ds=2*h+K*t+L*q
Y=((T+V)*t-2*V*r*q)/den
dd=4*h-2*r*t-Y
rhs=((C+E)*t+(D+F)*q-dd*ds)/(2*F)
for var,grad in [(h,-(4+3*Y/den)*ds-2*dd),(t,C+E+(2*r+(T+V-Y*J)/den)*ds-K*dd),(q,D+F-2*V*r*ds/den-L*dd)]:
    equal('Jacobian '+str(var),s.diff(rhs,var),grad/(2*F))
slope=4*h-s.Rational(5,8)*t/(3*h+3*t)
equal('DSZ regular start',rhs.subs({r:0,q:(t/8-slope*(2*h+3*t))/(9*slope-s.Rational(9,16))}),0)
u,p,w=s.symbols('u p w')
equal('flux split',r**2*e**2+4*d**2+4*b**2/r**2,(r*e-2*b/r)**2+4*(b*e+d**2))
equal('ratio derivative',(w-p*u)/u-p*(p-2),w/u+p-p**2)
equal('sectional optimum',(s.sqrt(10)*2-6)**2+12*(s.sqrt(10)*2-6),4)
R,H=s.symbols('R H')
equal('Weyl decomposition',2*(R/2)-s.Rational(4,3)*R,-R/3)
equal('constant curvature cancellation',64*s.pi**2-s.Rational(4,3)*s.pi*R*(48*s.pi/R),0)
equal('thermal defect',(1-p)*(1+(1+q)/(1-p))/2-1,(q-p)/2)
equal('FL integrated law',s.diff((r**2+H)/(2*r),r)*4*s.pi*r*(r**2+H)/(r**2-H),s.diff(s.pi*(r**2+2*H*s.log(r)),r))
equal('coexistence factor',3-8*u+5*u**4,(u-1)*(5*u**3+5*u**2+5*u-3))
# Check the regular singular formulation at r=18/13.
alpha=s.Rational(18,13)
equal('second chart factor',2*r*F,(r-alpha)*13*r*(r-6)/768)
Z=den*((C+E)*t+(D+F)*q-dd*ds)
equal('second chart indicial term',s.diff(Z,q),(D+F)*den-dd*den*L-2*V*r*ds)
z0=Z.subs(r,alpha)/den.subs(r,alpha)
u0=-2*V*r*L/den
equal('second chart quadratic',s.diff(z0,q,2),2*u0.subs(r,alpha))
equal('trace slope',s.diff(2*h-r*t,r)+2*t-r*q,t-r*q)
# Fixed-curvature SdS charge and first law. Here R is scalar curvature.
mass=r*(1-R*r*r/12)/2
Tbh=(1-R*r*r/4)/(4*s.pi*r)
fR=s.Symbol('fR')
SW=16*s.pi**2*r*r*(fR-w*R/3)+64*s.pi**2*w
equal('Kottler Weyl', (e-2*d/r+2*b/r**2).subs({e:4*m/r**3+R/6,d:-2*m/r**2+R*r/6,b:2*m/r+R*r**2/12}),12*m/r**3)
equal('Kottler entropy',SW,16*s.pi**2*r*r*fR+128*s.pi**2*w*mass/r)
equal('Kottler first law',Tbh*s.diff(SW,r),16*s.pi*(fR-w*R/3)*s.diff(mass,r))
equal('Weyl charge at de Sitter',SW.subs(r**2,12/R),192*s.pi**2*fR/R)
equal('Nariai limit',SW.subs(r**2,4/R),64*s.pi**2*fR/R+s.Rational(128,3)*s.pi**2*w)
# Logarithmic derivatives on the horizons of the two running-coupling families.
G=r**3/(r**3+r+H*m)
equal('BR radial', (r*s.diff(G,r)/G).subs(H,(2*m*r**2-r**3-r)/m),3-(3*r**2+1)/(2*m*r))
equal('BR explicit mass', (m*s.diff(G,m)/G + H/(2*r**2)).subs(H,(2*m*r**2-r**3-r)/m),0)
P=1-s.exp(-r**3/(2*m))
equal('Dymnikova scaling',r*s.diff(P,r)+3*m*s.diff(P,m),0)
X=(2-u)/4
equal('sectional envelope',X**2+(2-u)*(1-X)-(1-X**2),1-u-(2-u)**2/8)
print('All exact tests passed.')
