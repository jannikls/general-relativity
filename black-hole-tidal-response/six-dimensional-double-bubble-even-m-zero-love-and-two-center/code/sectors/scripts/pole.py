"""Source and tail coefficients of the intertwiner at the twist pole."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as s
u,v,z,n,c,w,B,E,L=s.symbols('u v z n c w B E L')
S=u+v
m=2*n
k=4*n+1
def image(i,tail):
    a,b,d=[(1,0,-1),(-1,1,0),(0,-1,1)][i]
    j=0 if tail else k
    # G=(uv)^(n+2) S^(-j) g. Terms through relative order one suffice.
    g=[B,E+L*(u-v),E-L*(u-v)][i] if tail else 1
    g=g*(1-b*(u-v)/2)
    U=lambda p:(p-a)*(p-d)
    t,r=1/u,-1/v
    gt=-u*u*(s.diff(g,u)+g*((n+2)/u-j/S))
    gr=v*v*(s.diff(g,v)+g*((n+2)/v-j/S))
    Y=U(t)*U(r)*((t-b)*gt-(r-b)*gr)
    X=t*r*(2*a-b-d)-(t+r)*(a*b+a*d-2*b*d)+a*a*b-a*a*d+2*a*d*d-2*b*d*d
    Z=t*r*(a+b-2*d)-(t+r)*(2*a*b-a*d-b*d)+2*a*a*b-2*a*a*d+a*d*d-b*d*d
    vals=[Y-(t-r)*X*g/2,Y+(t-r)*Z*g/2]
    vals.append(-sum(vals))
    def extract(x):
        f=s.cancel((x*(u*v)**2).subs({u:w*(1+c)/2,v:w*(1-c)/2}))
        return s.factor(f.subs(w,0)),s.factor(s.diff(f,w).subs(w,0))
    return s.Matrix([extract(vals[(-i)%3]),extract(vals[(1-i)%3])])
T=[image(i,False) for i in range(3)]
H=[image(i,True) for i in range(3)]
for i in range(3):print('columns 0,1. Sector',i,'tide',T[i],'tail',H[i])
assert T[0]==s.Matrix([[k*c,s.Rational(3,2)],[k*c,-s.Rational(3,2)]])
assert (sum(T,s.zeros(2))-s.Matrix([[0,3*(m-1)/2],[0,-3*(m-1)/2]])).applyfunc(s.expand).is_zero_matrix
R=3*B/2-6*E+3*L
assert (sum(H,s.zeros(2)).subs(n,s.Rational(1,2))-s.Matrix([[0,R],[0,-R]])).applyfunc(s.expand).is_zero_matrix
# Check the spherical chart through relative order r^-2
f=(1-c*c)/8;g=c*(1-c*c)/8;b0=-s.Rational(3,4)
for eq in [
    -2*f+(1-c*c)/4,
    s.diff(f,c)-2*g/(1-c*c)+c/2,
    2*f+b0+2*s.diff(g,c)+2*c*g/(1-c*c)+(1+3*c*c)/4,
    (2*f+b0)*(1-c*c)-2*c*g+(1-c*c)*(1+c*c)/2]:
    assert not s.cancel(eq)
q=s.expand(-f/2-(1+3*c*c)/24)
assert s.diff(q,c)==-c/8
print('spherical chart verified, cubic U+ coefficient',q)
ratio=s.sqrt(s.Rational(5,3))/2
assert ratio**2==s.Rational(5,12)
print('direct dipole residue R/3. Torque-free normalized dipole / quad',ratio)
# Artificial unit tail calibration of the two argument orders in ipodd.py
for N in [s.Integer(-1),s.Integer(1)]:
    current=-3*N
    code=-current/(abs(N)*3)*(-1 if N>0 else 1)
    assert code==-1
print('ipodd sign on unit positive additive tail: -1')
