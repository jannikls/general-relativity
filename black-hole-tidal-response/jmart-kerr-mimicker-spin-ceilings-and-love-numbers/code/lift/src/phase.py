"""Exact leading odd-multipole phase test in dimensionless orbital variables."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from itertools import permutations, product
import sympy as s
Q=s.Rational
a,b,u,z,v=s.symbols('a b u z v')
# a=S2*v^5/M^3, b=M3*v^6/M^4. Keep degree two, z first order.
# In Ernst (1-Z)/(1+Z), Im Z at c=0 is -a*v/(2*u^3).
tw=-a*v/(2*u**3)
nonlin=-s.expand(2*(s.I*tw)**2)/(2*v**2)
L=u**2/2+1/u-z*z/(2*u**3)-3*a*z/u**3-3*b*z/(2*u**5)+nonlin
height=s.solve(L.diff(z).subs(u,1),z)[0]
du=s.expand(-L.diff(u).subs({z:height,u:1})/3)
dr=s.expand(du+height**2/2)
# E = Omega dL/dOmega - L. Current term is linear in Omega.
energy=s.expand(2*du+height**2/2+3*b*height/2-nonlin.subs(u,1))
def vec(P):return [s.expand(P).coeff(a,2-i).coeff(b,i) for i in range(3)]
e=[-x*(12+i) for i,x in enumerate(vec(energy))]
assert vec(dr)==[Q(19,2),12,Q(15,4)] and e==[-171,-195,-Q(231,4)]
print("z, delta cylindrical, delta spherical, energy, relative derivative",height,du,dr,energy,e)
phase=lambda P:[Q(40,(5+i)*(2+i))*(e[i]-f) for i,f in enumerate(vec(P))]
g=s.Symbol('g')
infer=phase(4*dr+g*height**2)
print('general angular slope',infer)
for i,f in enumerate([908,-580,-Q(1545,14)]):print('inferred slope',i,s.solve(infer[i]-f,g))
for d in [0,2,-Q(31,16)]:print('slope',d,phase(4*dr+d*height**2))
assert phase(4*dr+2*height**2)==[-908,-580,-Q(1545,14)]
# Distributional integration by parts. Unit S2 is spin density -dz(delta)/2.
x,y,w=s.symbols('x y w'); xyz=s.Matrix([x,y,w]); J=range(3)
def current(P,i):
    # curl(spin)/2. Test the first moment by a symmetric pair at +-h too.
    if i==2:return 0
    f=(-1)**(1-i)*P.diff(xyz[1-i]).subs({x:0,y:0})
    unit=f.diff(w).subs(w,0)/4
    h=s.Symbol('h')
    assert s.expand(f.subs(w,h)-f.subs(w,-h)).coeff(h,1)/8==unit
    return unit
def stf(A):return (A+A.T)/2-s.eye(3)*A.trace()/3
def delta(i,j):return int(i==j)
def X3(i,j,k):
    return xyz[i]*xyz[j]*xyz[k]-xyz.dot(xyz)*sum(delta(p,q)*xyz[r] for p,q,r in [(i,j,k),(i,k,j),(j,k,i)])/5
def boost(i,j,l):
    return 4*current(xyz[i]*xyz[j],l)-Q(20,21)*sum(current(X3(i,j,k).diff(xyz[l]),k) for k in J)
def angmoment(P,k,shift=None):
    v=xyz.cross(s.Matrix(s.symbols('j0:3')))[k]
    terms=[P*v.diff(s.Symbol('j'+str(i))) for i in J]
    return sum(current(t if shift is None else t.diff(xyz[shift]),i) for i,t in enumerate(terms))
J2=stf(s.Matrix(3,3,lambda i,j:angmoment(xyz[i],j)))
assert J2==s.diag(-Q(1,4),-Q(1,4),Q(1,2))
# By axial symmetry evaluate derivatives at phase zero. n'''=-ey, n''''=ex.
ex,ey,ez=[s.eye(3)[:,i] for i in J]
for l in J:
    B=stf(s.Matrix(3,3,lambda i,j:boost(i,j,l)))
    assert B==Q(4,3)*stf(ez*(s.eye(3)[:,l].cross(ez)).T)
def J3(i,j,k):
    return -sum(angmoment(xyz[p]*xyz[q],r,0) for p,q,r in permutations([i,j,k]))/6
trace=[sum(J3(i,i,k) for i in J) for k in J]
def stf3(i,j,k):
    return J3(i,j,k)-sum(delta(p,q)*trace[r] for p,q,r in [(i,j,k),(i,k,j),(j,k,i)])/5
octu=Q(5,32*84)*sum(stf3(i,j,k)**2 for i,j,k in product(J,repeat=3))
sq=lambda T:s.expand(sum(x*x for x in T))
kerr=Q(5,32)*Q(16,45)*sq(Q(3,2)*stf(ey*ez.T))
assert octu==Q(1,504) and kerr==Q(1,16)
def flux(z,rec):
    t=s.Symbol('t'); n=s.Matrix([s.cos(t),s.sin(t),0])
    A=stf((n+z*ez)*(n+z*ez).T)
    # central velocity -n', its third derivative is -ex.
    recoil=stf(s.Matrix(3,3,lambda i,j:-boost(i,j,0)))*rec
    return s.expand(sq(A.diff(t,3).subs(t,0)+recoil)/32-1)
assert s.expand(flux(height,0)-height**2/16)==0
f=s.expand(4*du+flux(height,a)+octu*a**2)
print('STF current quadrupole',J2,'recoil+orbit sideband',flux(height,a),'octupole',octu,'Kerr test',kerr)
print('flux',vec(f),'phase',phase(f),'absolute magnitude ratio',s.N(-908/phase(f)[0],12))
assert vec(f)[0]==Q(7003,336) and phase(f)==[-Q(64459,84),-Q(18055,36),-Q(21885,224)]
print('PASS')
