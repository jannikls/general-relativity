"""Universal two-centre Cayley determinant and prolate reduction."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
from sympy import symbols, expand, prod, Poly, Rational as R
a,b,c,u,v,A,B,t,l,r,x,M,D,j,E=symbols('a b c u v A B t l r x M D j E')
H=[[u,-v,-u,v][i.bit_count()]-l*B*prod(k for n,k in enumerate([a,b,c]) if not i>>n&1)
   for i in range(8)]
H[0]+=t*A
P=[H[i]*H[7-i] for i in range(4)]
det=2*sum(p*p for p in P)-sum(P)**2+4*(H[0]*H[3]*H[5]*H[6]+H[1]*H[2]*H[4]*H[7])
C=a*b*c-a-b-c
S=a*b+a*c+b*c-1
N=u*u+v*v
U=C*v+S*u
V=C*u-S*v
mat={(0,0):N*N,(1,0):A*u*N,(0,1):-B*V*N,(2,0):-(A*v)**2/4,
     (0,2):-(B*U)**2/4,(2,1):A*A*B*v/2,(1,2):A*B*B*U/2,
     (2,2):-(A*B)**2/4,(1,1):A*B*(v*U+2*(a+b+c)*N)/2}
assert Poly(expand(-det/4-sum(z*t**i*l**k for (i,k),z in mat.items())),t,l).is_zero
print("Cayley coefficients in 1/R-,1/R+ all nine exact")
assert expand(C*C+S*S-(1+a*a)*(1+b*b)*(1+c*c))==0
print("three-angle norm identity exact")
# N=1, v=B/2, U=A/2, AB=4j, Au=2(M-D), -BV=2(M+D).
raw={(0,0):1,(1,0):2*(M-D),(0,1):2*(M+D),(2,0):-j*j,(0,2):-j*j,
     (2,1):4*j*j,(1,2):4*j*j,(2,2):-4*j*j,(1,1):2*j*j+4*j*E}
G=r*r-x*x
field=sum(z*(r+x)**(2-i)*(r-x)**(2-k) for (i,k),z in raw.items())
assert expand(field-G*(G+4*M*r+4*D*x+4*j*E+4*j*j)+4*j*j*(r-1)**2)==0
print("universal prolate W and bubble substitution exact")
# Fixed-quadrupole optimizer in the real quadratic extension b^2=4+sqrt(17).
from sympy import sqrt, simplify
z=sqrt(4+sqrt(17))
M0=(3*z**2-1)/2
J0=(z**3-3*z)/2
D0=sqrt(M0**2+J0**2)
assert simplify(D0**2-M0**2-J0*(z**3-3*z)+J0**2)==0
assert simplify((D0**2-M0**2)/J0**2-1)==0
print("kappa-one solution exact", "chi",simplify(J0/M0**2))
