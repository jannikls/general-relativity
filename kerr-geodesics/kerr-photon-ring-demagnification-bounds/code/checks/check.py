"""Independent polar integral, spherical potential and optical-potential tests.
No seed, C++ or upstream Python input. Consult the common table only at the end.
"""
from mpmath import mp as m, iv
import sympy as sy
from pathlib import Path
import csv
m.dps=200
iv.dps=185
I=iv.mpf
out={}
def record(k,x):
    print(k,m.nstr(m.mpf(x.mid),45),'diam',m.nstr(m.mpf(x.delta),5))
    out[k]=x

# Starting from R=R'=0 eliminate lambda and B^2=eta+(lambda-a)^2.
r,a,x,b=sy.symbols('r a x b')
D=r*r-2*r+a*a
lam=(r*r+a*a-2*r*D/(r-1))/a
eta=4*r*r*D/(r-1)**2-(lam-a)**2
R=(x*x+a*a-a*lam)**2-(x*x-2*x+a*a)*(eta+(lam-a)**2)
assert all(sy.cancel(sy.diff(R,x,j).subs(x,r))==0 for j in (0,1))
k2=sy.factor(sy.diff(R,x,2).subs(x,r)/2)
q=sy.factor((eta+lam**2-a*a)/k2)
assert sy.cancel(a*a*eta/k2**2-(q*q-1)/12)==0
assert sy.cancel(q-(3*r*(r-1)**2/(2*((r-1)**3+1-a**2))-1))==0
print('k^2',k2,'q',q,'dq/dr',sy.factor(q.diff(r)),'dq/da',sy.factor(q.diff(a)))
# The sole positive q maximum is bracketed by the sign of dq/dr.
ac=I(9999)/10000
e=1-ac**2
def deriv(t): return (3*t+2)*e-t**3
t=m.findroot(lambda x:(3*x+2)*(1-m.mpf('.9999')**2)-x**3,(m.mpf('.02'),m.mpf('.2')))
def box(x,rad='1e-160'):
    return I(m.nstr(x,176))+I([-1,1])*I(rad)
tb=box(t)
assert deriv(tb.a)>0 and deriv(tb.b)<0 and tb>iv.sqrt(e)
# Integrate the binomial series in sin^2. The absolute coefficient of
# m^j in either normalized function is <=1. Geometric bound for the tail.
def leg(z):
    assert abs(z)<I(1)/8
    K=E=c=I(1)
    for j in range(1,216):
        c=c*z*(2*j-1)**2/(2*j)**2
        K=K+c
        E=E-c/(2*j-1)
    tail=I([-1,1])*(I(1)/8)**216*8/7
    return (K+tail)*iv.pi/2,(E+tail)*iv.pi/2
def orbit(a,r):
    d=r*r-2*r+a*a
    P=2*r*d/(r-1)
    L=(r*r+a*a-P)/a
    C=P**2/d
    H=C-(L-a)**2
    assert H>0
    S=H+L**2-a*a
    A=(S+iv.sqrt(S**2+4*a*a*H))/2
    T=a*a*H/A
    freq=iv.sqrt(2*P+4*r*r-C)
    return 2*freq*leg(-T/A)[0]/iv.sqrt(A),C,L
g,_,_=orbit(ac,1+tb)
assert g>I('.807067') and g<I('.807068')
record('bound/r',1+tb)
record('bound/gamma',g)
record('bound/max',iv.pi)
# Stronger cap as negative control
def uncapped(a):
    t=m.findroot(lambda t:t**3-(1-a*a)*(3*t+2),('.02','.1'))
    return orbit(I(str(a)),1+box(t))[0]
un=uncapped(m.mpf('.99999'))
assert un<I('.807067')
print('rejected cap-free bound at 0.99999, gamma',m.nstr(m.mpf(un.mid),32))
# Equatorial edges via trigonometric solution
edges=[]
for sign in [1,-1]:
    rc=2+2*m.cos(2*m.acos(sign*m.mpf('.9999'))/3)
    r=box(rc)
    poly=lambda x:x*(x-3)**2-4*ac**2
    assert poly(r.a)*poly(r.b)<0
    L=(r*r+ac**2-2*r*(r*r-2*r+ac**2)/(r-1))/ac
    edges.append(-L)
dh=edges[0]-edges[1]
record('sky/9999/90/horizontal',dh)
record('sky/9999/90/asym',1-dh/iv.sqrt(108))
# On axis, integrate dtheta with the positive Legendre parameter a^2/B^2.
rk=I(27)/10
b=rk**2*(3-rk)/(1+rk)
assert (b-I(2187)/3700).a<=0<=(b-I(2187)/3700).b
Bc2=(rk*rk+b)**2/(rk*rk-2*rk+b)
Bc=iv.sqrt(Bc2)
K,E=leg(b/Bc2)
G=2*K/Bc
gamma=iv.sqrt(6*rk**2+2*b-Bc2)*G
U=(gamma/iv.pi)**2
P=(rk**2+b)/(rk**2-2*rk+b)
angle=iv.sqrt(b)*(P-1)*G
delay=2*Bc*E
dt=iv.pi*Bc-delay
for k,z in [('target/d',2*Bc),('target/delta',Bc/iv.sqrt(27)-1),('model/Kerr/g',gamma),
            ('model/Kerr/w',iv.exp(-gamma)),('model/Kerr/U',U),('twin/KerrDelta',iv.pi+angle),
            ('twin/staticDelta',iv.pi),('twin/KerrTau',delay),('twin/staticTau',iv.pi*Bc)]:
    record(k,z)
print('spin',m.nstr(m.mpf(iv.sqrt(b).mid),30))
print('azimuth gap',m.nstr(m.mpf(angle.mid),43),'delay gap',m.nstr(m.mpf(dt.mid),43))
assert I('1.056935')<angle<I('1.056945') and I('.09319')<dt<I('.09320')
print('rejected rotation-only assertion by strict delay gap')
# Stationary optical potential H=r^2/A, at the orbit U=r^4 H" / (2 H^2).
# Solve using a different residual and a new preconditioner.
r,u,h,c,v=sy.symbols('r u h c v')
n=(r-u)**3*(r-h)
F=n+r*r*(2*r-u)
H=r*r*F/n
f=[H-c,H.diff(r),r**4*H.diff(r,2)-2*c**2*v]
def fn(z):
    return sy.lambdify([r,u,h,c,v],z,'math',cse=True)
F0=fn(f)
JF=fn([[sy.diff(z,j) for j in (r,u,h)] for z in f])
cc,vv=m.mpf(Bc2.mid),m.mpf(U.mid)
X=m.findroot(lambda *x:F0(*x,cc,vv),('2.8','.15','1.75'),maxsteps=50)
R=m.inverse(m.matrix(JF(*X,cc,vv)))
def dec(x): return I(m.nstr(x,168))
mid=list(map(dec,X))
rad=I('1e-145')
B=[x+I([-1,1])*rad for x in mid]
J=JF(*B,Bc2,U)
res=F0(*mid,Bc2,U)
for i in range(3):
    move=abs(sum(dec(R[i,k])*res[k] for k in range(3)))/rad
    lip=sum(abs(int(i==j)-sum(dec(R[i,k])*J[k][j] for k in range(3))) for j in range(3))
    assert move<I('.5') and lip<I('.5')
    print('row',i,'move/rho <=',m.nstr(m.mpf(move.b),8),'L <=',m.nstr(m.mpf(lip.b),8))
for k,z in zip(['r','l','h'],B): record('twin/'+k,z)
rb,ub,hb=B
assert rb>hb>ub>0
# Independently count sign changes of the shifted numerator of H'.
p=sy.Poly(sy.cancel(H.diff(r)*n**2/(2*r*(r-u)**2)).subs(r,r+h),r)
coef=fn(p.all_coeffs())(rb,ub,hb,Bc2,U)
signs=''.join('+' if y>0 else '-' if y<0 else '?' for y in coef)
assert signs=='++++---'
# On [0,h] bound F via signs after x->hx/(1+x), splitting as needed.
def pos_box(lo,hi):
    coeff=sy.Poly(sy.cancel((1+x)**4*F.subs(r,(lo+hi*x)/(1+x))),x).all_coeffs()
    return all(y>0 for y in fn(coeff)(rb,ub,hb,Bc2,U))
assert all(pos_box(h*sy.Rational(j,32),h*sy.Rational(j+1,32)) for j in range(32))
print('H derivative signs',signs,'F>0 on 32 cells and trivially beyond h')
# Compare only AFTER finishing the independent proof. Endpoints here
# are parsed outward. Test strict containment in published bounds.
d={k:(I(lo),I(hi)) for k,lo,hi in list(csv.reader(open('../data/bounds.tsv'),delimiter='\t'))[1:]}
for k,y in out.items():
    l,h=d[k]
    assert l<y<h,(k,y,l,h)
print('Independent enclosures strictly inside',len(out),'common intervals')
for i in [17,30]:
    t='fixed/'+str(i)+'/RN/'
    A=d[t+'A'][0]
    gg=d[t+'g'][0]
    print('Twin fixed-angle thresholds percent',i,*(float((max(A,abs(z-1))*100/3).mid) for z in [gg/gamma,iv.exp(gamma-gg)]))
for op,sgn in [('Cubic',1),('Quartic',-1),('EdGB',1)]:
    base='linear/'+op+'/'
    c=sgn*m.mpf(d[base+'dg'][0].mid)
    dd=abs(m.mpf(d[base+'D'][0].mid))
    for i in [0,17,30]:
        v=dd*m.tan(m.radians(i))**2/2
        print(op,i,*[f'{float((max(v,k*abs(c+5*v/2)) if i else k*abs(c)/(1+(c<0)*5*k/2))/3):.6f}' for k in [1,m.pi]])

# Recompute the polar cap from lambda=0 with interval verification.
def polar_eq(x): return x**3-3*x**2+ac**2*(1+x)
rp=box(m.findroot(lambda x:x**3-3*x**2+m.mpf('.9999')**2*(1+x),'2.5'))
assert polar_eq(rp.a)<0<polar_eq(rp.b)
gp,C,L=orbit(ac,rp)
for key,value in [('bound/polarR',rp),('bound/polarGamma',gp),('bound/polarD',C/27)]:
    lo,hi=d[key]
    assert lo<value<hi
    record(key,value)
# Directed rounding audit. Display only stable rounded values and report
# ambiguous last digits for witness differences.
for k,(l,h) in d.items():
    if k.startswith('witness/') and 'error' in k:
        print(k,m.nstr(m.mpf(l.mid),16),m.nstr(m.mpf(h.mid),16))
    if k.startswith('finite/') and k.endswith(('/ratio','/shift','/sigma')):
        print(k,*(f'{float(y.mid):.8f}' if k.endswith('/ratio') else f'{100*float(y.mid):.3f}%' for y in [l,h]))
print('PASS')
