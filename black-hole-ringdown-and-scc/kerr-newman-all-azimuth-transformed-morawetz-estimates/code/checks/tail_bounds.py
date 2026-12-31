"""14 independent exact-rational sufficient bounds. The estimates use p=1/S
and d,h <= 2^-25 / S^2. The corresponding magnitude of either log derivative
through order two is at most that of its undifferentiated variable."""
from fractions import Fraction as Q
def pos(name,r):
    if not isinstance(r,Q) or r<=0: raise ArithmeticError((name,r))
    print(name,r,'positive')
p=Q(1,128)
eps=Q(1,65536)
eta=Q(1,256)
u=Q(1,2**25)
# d*constant plus z times the sum 2d-alpha*h-3q h^2/4+N*h.
# |d*constant| <= 3 u. |alpha| <= 7/6. j derivatives of h^2 cost 2^j.
# |z^(j)|<=1, hence j derivatives of z times a term cost at most 2^j.
for j in range(3):
    remainder=3*u+2**j*((2+Q(7,6))*u*p*p+Q(3,4)*2**j*(u*p*p)**2+u)
    pos('remainder '+str(j),eps-remainder)
pos('weak plateau',Q(1,4)-8*(Q(1,64)+2*eta+eps))
pos('negative plateau',eta/2-2*eps)
iy=Q(1,2**20)
pos('falling',Q(1,4)-(6+Q(5,2)*eps+Q(1,8))*iy)
pos('P/Y',Q(1,3)-Q(1,4)-(4+eps)*iy)
pos('P dot',1-eps*iy)
pos('P ddot',1-eps*iy)
pos('small D',Q(1,64)-(10*p**4+p*p+Q(8,3)*(p**4+p**3))/2**35-Q(4,3)*p/2**17)
# Enlarge every normalized lower-order error in (9) to 2^22.
u=514+(2**20+2)
maxerr=14+16+Q(7,3)*u
if maxerr>=2**22:raise ArithmeticError(maxerr)
pos('barrier drift',2**55-((1+2**22)*2**22+2**22+Q(1+27*2**22,16)))
pos('left G minus half',Q(1,2)-Q(1024+32768,4*2**18))
pos('right G minus half',Q(1,2)-Q(1024+32768,2**20))
pos('right tiny D G minus quarter',Q(1,4)-Q(32768,2**20))
print('PASS 14 whole-range rational checks')
