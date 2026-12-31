"""Reconstruct the quadrupolar source basis and log spectrum independently."""
from flux import *
F,J,A,dbl,beta,star=pickle.load(open('static.bin','rb'))
gap=(b-s)/2
X=(b+s)/(b-s)
x=(r-b)/gap+1
dd=x**2-1
T=-(X*x+1)/(r/gap)
q=3*x
pl=(3*x**2-1)/2
data=[(-3*pl,T*pl,0,-dd*q/6),(0,(X**2-1)*dd*q*gap/r,0,-(r/gap)*T*pl-X*dd*q/6),
      (3*dd,T*3*dd,2*q,-x*(x**2-3))]
Fs=S.zeros(6,3)
for j,(a,w,k,z) in enumerate(data):
    Fs[:,j]=S.Matrix([-a-w,0,-2*w,w-a,2*k-2*w,z])
Fs=Fs.applyfunc(rat)
def lead(v,n):return S.expand(rat(v*r)).coeff(r,n+1)
C=S.Matrix([[lead(-Fs[0,j]+Fs[3,j]/2,2),lead(Fs[3,j],2),lead(Fs[5,j],3)] for j in range(3)]).T
G=(Fs*C.inv()).applyfunc(rat)
assert all(rat(t)==0 for t in G[:,0]-F)
Z=S.zeros(6,3)
Z[1,:]=(-apply(G,1)[1,:]/R0[1,1]).applyfunc(rat)
assert all(rat(t)==0 for t in Z[:,0]-J)
print('unit U source and shift match independent 5D solve')
# Generic cap evaluation for smooth H=N and finite derivatives
v=S.Matrix(S.symbols('v0:6'))
v[2]=v[3]
assert all(rat(t.subs(r,b))==0 for t in P0)
assert all(rat(t.subs(r,b))==0 for t in G.T*D*v)
assert all(rat(t.subs(r,b))==0 for t in G.T*Q1*Z)
print('cap W0 and frequency correction vanish for arbitrary smooth second-order data')
K=(G.T*apply(G,2)-Z.T*apply(G,1)).applyfunc(rat)
assert K==K.T
res=K.applyfunc(lambda e:S.factor(rat((r-s)**2*e).diff(r).subs(r,s)))
# Direct asymptotic normalization from the three flat decaying fields.
fake=S.Matrix([[-1,S.S.Half,0],[0,0,0],[-1,-S.S.Half,0],[0,1,0],[-1,-S.S.Half,0],[0,0,r]])/r**3
Wmat=(G.T*(P0*fake.diff(r)+D*fake)-G.diff(r).T*P0*fake).applyfunc(lambda t:S.limit(rat(t),r,S.oo))
print('raw potential pairing',Wmat)
assert Wmat==S.diag(-2,-S.Rational(3,2),-36*s*b)
# A'=-r² delta(psi)/D. Convert the decaying column to the same dual-scalar
# units as the growing one. Their radial powers are -2 and +3, respectively.
Wmat=Wmat*S.diag(1,1,-S.Rational(3,2))
print('dual-normalized pairing',Wmat)
running=(Wmat.inv()*res).applyfunc(S.factor)
print('running',running)
assert rat(running[0,0]-beta)==0
vals=s**3*(b-s)**4*S.diag(S.Rational(1,180),-S.Rational(1,120),S.Rational(1,30))
assert all(rat(v)==0 for v in running*C-C*vals)
print('full l=2 residue spectrum',vals,'in the static ladder basis')
