"""Recombine the raw Einstein and wave equations into the five polar rows."""
if not __debug__:raise RuntimeError('optimization')
import sympy as S
ns={a:S.Function(a) for a in ('Y','a','alpha','K','M','J','H','f','h','df','dh')}
t,r,z,L=S.symbols('t r z L')
Y=ns['Y'](z)
a,b,h,j=S.symbols('a b h j')
u,v,m,n=S.symbols('u v m n')
ht,hr,jt,jr=S.symbols('ht hr jt jr')
sub={Y:1,Y.diff(z):1,z:0}
for obj,F in [('a',a),('alpha',a*b),('J',a*a*b*j),('M',a*a*h),('H',a*a*b*b*h)]:
 f=ns[obj](t,r)
 sub[f]=F
 for x,A,B,H,J in [(t,u,v,ht,jt),(r,m,n,hr,jr)]:
    sub[f.diff(x)]=S.diff(F,a)*a*A+S.diff(F,b)*b*B+S.diff(F,h)*H+S.diff(F,j)*J
rows={}
for line in open('polar.txt'):
 name,eq=line.split(' = ')
 if name in ['EKG02','EKG12','EKG22','KG1','KG2']:
    rows[name]=S.sympify(eq,locals=ns).xreplace(sub)
p=[ns[q](t,r) for q in ['df','dh']]
K=ns['K'](t,r)
R=[ns[q](t,r).diff(r) for q in ['f','h']]
T=[ns[q](t,r).diff(t) for q in ['f','h']]
def dot(w):return sum(i*j for i,j in zip(w,p))
mixed={jr:(ht+2*h*u+4*dot(T)+K.diff(t))/b-2*j*(m+n),hr:(jt+2*j*u)/b+4*dot(R)+K.diff(r)-2*h*(m+n)}
for q in ['EKG02','EKG12']:assert S.cancel(rows[q].subs(mixed))==0
def wave(y):return b*b*(y.diff(r,2)+(2/r+n)*y.diff(r)-L*a*a/r**2*y)-y.diff(t,2)+v*y.diff(t)
extra=b*b*((2-4*m*r-2*n*r)*h+8*r*dot(R)-(2+2*n*r)*K)+4*b*j*r*u
assert S.cancel(2*a*a*b*b*rows['EKG22'].subs(mixed)+r*r*wave(K)-extra)==0
for i in range(2):
    X,Z=R[i],T[i]
    H=b*b*(X.diff(r)+(2/r-2*m-n)*X)+Z.diff(t)-(2*u+v)*Z
    J=2*b*((m+n-1/r)*Z+u*X-X.diff(t))
    rhs=wave(p[i])-h*H-j*J+4*Z*dot(T)-4*b*b*X*dot(R)
    assert S.cancel(a*a*b*b*rows['KG'+str(i+1)].subs(mixed)-rhs)==0
print('raw to mixed, angular and two scalar wave equations PASS')
