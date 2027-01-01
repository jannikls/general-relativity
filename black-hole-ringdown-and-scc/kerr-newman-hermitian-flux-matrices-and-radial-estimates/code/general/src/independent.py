"""Second exact proof using SymPy. No FLINT expression files or primary scripts."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from sympy import symbols, expand, cancel, I, conjugate, Matrix, eye, zeros, diff
from sympy import Rational as Fr
from time import monotonic
import sympy, resource, socket
start=monotonic()
print("symbolic", "sympy",sympy.__version__)
p,l,x,v,d,t,u,k,y,Q,z,m,w,e=symbols('p l x V D t U k y Q z m w e',real=True)
def zero(b):
    assert expand(b)==0,expand(b)
def angular(p,l,K,F):
    return ((l-3*p)**2*(K-9*p*p+2)**2-(l*l-K)*K*K
            +p*(K-l*l)*(117*p**3-24*p*p*l-14*p*K-24*p+8*l)
            +4*(K-3*p*p-2*p*l)*F)
# Verify a compact solution of the Hermitian conservation law directly.
X=(-8*v*(v*v+x*x)+4*d*((l*l+u*u-9*p*p+2)*v+2*p*u*x-3*t*v*v-t*x*x)
   +d*d*t*(l*l+u*u-19*p*p-2*p*l-6*t*v+4)-d**3*t**3)
Y=(4*d*v*((3*p-l)*v-u*x)+d**2*((3*p-l)*(9*p*p-l*l-2)
   +(10*p-2*l)*t*v+(l-p)*u*u)+d**3*(p-l)*t*t)
Z=(4*d*v*((3*p-l)*x+u*v)+d**2*((3*p*p+2*p*l-l*l+2*t*v-u*u-2)*u+4*p*t*x)
   +d**3*t*t*u)
T=d*d*(-2*v*((3*p-l)**2+u*u)+d*t*(l*l+u*u-3*p*p-2*p*l)-d*d*t**3)
B=Matrix([[X,Y-I*Z],[Y+I*Z,T]])
A=Matrix([[0,d*(u+I*(3*p-l))],[u+I*(3*p+l),-4*x+2*I*(v+t*d)]])
D=lambda f: diff(f,x)+2*x*diff(f,d)+(2*p*u-t*x)*diff(f,v)+2*p*t*diff(f,u)
assert B==B.H
for f in d*B.applyfunc(D)+A.H*B+B*A: zero(f)
K=l*l+u*u-2*t*v-t*t*d
F=(u-2*p*t*x)**2+(1-4*p*p)*(x*x-d)*t*t
for f in (K,F,u-2*p*t*x): zero(D(f))
target=d**4*(4*(u-2*p*t*x)**2+angular(p,l,K,F))
zero(B.det()+target)
assert expand(B.det()+target.subs(t,-t))!=0
# Identification with the three-fold radial map.
row=Matrix([[1,0]])
for j in range(3):
    row=(d*row.applyfunc(D)+row*A+(2*(1-j)*x-I*(2*v+t*d))*row).applyfunc(expand)
for f in -I*row.conjugate().T-B[:,0]: zero(f)
print("PASS compact conserved B, local invariants, determinant, map column, sign breaker")
# Independent Taylor calculation at the equator. k=z-m and y=beta*z.
j=k+y
h=2*p*y
C=3*p
az=(4*p*p-1)*y/2-k
A0=[Matrix([[j,C-l],[C+l,-j]]),Matrix([[0,h],[h,4]]),
    Matrix([[-az,0],[C+l,az]]),Matrix([[0,0],[h,4]])]
W=[k,0,-az,0]
row=[Matrix([[c,0]]) for c in [1,0,-1,0,0]]
for i in range(3):
    row=[((n+1)*row[n+1]+sum((row[r]*(A0[n-r]+W[n-r]*eye(2))
          for r in range(n+1)),zeros(1,2))).applyfunc(expand) for n in range(len(row)-1)]
a=y*y*(p-l)+y*k*(10*p-2*l)+(l-3*p)*(l*l-9*p*p+2-4*k*k)
b=y**3+y*(-l*l+2*l*p+3*p*p)+2*k*(l-3*p)**2
c=y**3+6*y*y*k+y*(-l*l+2*l*p+12*k*k+19*p*p-4)+4*k*(-l*l+2*k*k+9*p*p-2)
for f in row[0]-Matrix([[c,a]]): zero(f)
for f in row[1]+row[0]*A0[0]-j*row[0]-(C+l)*Matrix([[a,b]]): zero(f)
zero(a*a-b*c-angular(p,l,l*l-2*y*k-y*y,(4*p*p-1)*y*y))
print("PASS equator from local Taylor coefficients, no eigenvalue division, square=N")
# Rational chart l=sign*(3/(2Q)+Qe), E=3e+Q²e². Work directly from the
# equator. Cancel first and then take Q=0. No truncation or interpolation.
def eqnorm(L):
    return (a*a-b*c).subs({p:1/(2*Q),l:L,k:z-m,y:2*Q**2*z/(1-Q**2)})
E=3*e
alpha=z*z-m*z
for sign,goal in [(1,E**2*(E+2)**2-8*E*(alpha*(5*E+6)-12*z*z)+144*alpha**2+144*w*w),
                  (-1,(E+2)**2-4*alpha)]:
    N=eqnorm(sign*(3/(2*Q)+Q*e))
    scaled=9*N/Q**2+144*w*w if sign==1 else N*Q**2/9
    top,bot=cancel(scaled).as_numer_denom()
    assert bot.subs(Q,0)!=0
    zero(top.subs(Q,0)-bot.subs(Q,0)*goal)
    print("PASS branch",sign,"denominator at Q=0",bot.subs(Q,0),"target",goal)
# A rational off-spectrum counterexample. These numbers must not be used
# as eigenvalues when asserting universal positivity.
bad=False
for M in [1,2,-1,-2,3]:
    for W in [Fr(1,8), Fr(1,2),1,2,4,8]:
        for L in range(-6,7):
            nc=eqnorm(L).subs({Q:Fr(1,2),z:W*Fr(1,2),m:M})
            cc=nc/8+W**2*Fr(1,2)
            if cc<0:
                print("BREAK unrestricted lambda: a=Q=1/2, m",M,"omega",W,"lambda",L,"N",nc,"c",cc)
                bad=True
                break
        if bad: break
    if bad: break
assert bad
# Phase powers from the two simple eigenvectors of the infinity matrix.
q=Q**2
b0=2*Q/(1-q)
beta=Q*b0
H0=Matrix([[0,b0*w],[b0*w,2*I*w*(1+beta)]])
H1=Matrix([[0,-q*b0*w+I*(3/(2*Q)-l)],[-q*b0*w+I*(3/(2*Q)+l),-3-4*I*beta*w]])
for arg,ev,power in [(Q,I*beta*w,-3),(1/Q,I*(2+beta)*w,4*I*w)]:
    col=Matrix([1,I*arg])
    for f in (H0-ev*eye(2))*col: assert cancel(f)==0
    assert cancel((col.T*(H1+2*ev*Matrix([[0,0],[0,1]])-power*eye(2))*col)[0])==0
print("PASS infinity eigenpairs and exponents -3, 4i omega")
print("seconds",monotonic()-start,"rss_native",resource.getrusage(0).ru_maxrss)
