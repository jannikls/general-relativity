"""First-order Laurent compatibility and differential jets over a rational field."""
from sympy import QQ
from sympy.polys.fields import field
K,x,L,A,W,r=field('x,L,A,W,r',QQ)
one=K.one
def check(label,*a):
    if any(v!=0 for v in a): raise ArithmeticError(label,*[str(v)[:90] for v in a])
    print(label,len(a),'zeros',flush=True)
B=2*x*W/(1-x)
D=r**2-2*r+A+x
dr=2*r-2
P=2*W*(r**2+A)+B*D
c=one*3/2
am=c-L-B*(r-x); bm=c+L-B*(r-x)
ap=c+L+B*(r-x); bp=c-L+B*(r-x)
U=P-dr
# Factorial-scaled jets of g and its companion at a generic ordinary point.
for start in (0,1):
    g=[one*start]; v=[one*(1-start)]
    for n in range(5):
        oldg=g[n-1] if n else 0
        oldv=v[n-1] if n else 0
        old2=g[n-2] if n>=2 else 0
        v.append((B*v[n]-(bm*g[n]-B*oldg)/x)/(n+1))
        g.append((am*v[n]-B*oldv-(U+n*dr)*g[n]-
                 (U.diff(r)+n-1)*oldg-(2*W+B)*old2)/(D*(n+1)))
    # Reconstruct ap*Vplus = Z, no division by ap.
    Z=D*24*g[4]+(P+2*dr)*6*g[3]
    Zp=D*120*g[5]+(P+3*dr)*24*g[4]+(P.diff(r)+4)*6*g[3]
    check('jet input '+str(start),ap*Zp-B*Z-ap*B*Z+ap**2*bp*6*g[3]/x)
# g=sum c_j r^(2-j), V=sum v_j r^(3-j). Eliminate v_j only.
u0=B*(A+x)+2*W*A+2
u1=-2*B-2
aa=c-L+B*x
bb=c+L+B*x
def coeff(n,C):
    def at(j): return C[j] if 0<=j<len(C) else K.zero
    last=K.zero
    for j in range(n+1):
        prev=last
        last=-at(j)/x+((4-j)*prev+bb*at(j-1)/x)/B
    return ((2*W+B)*at(n)+B*last + (u1+3-n)*at(n-1) - aa*prev
            +(u0-2*(4-n))*at(n-2)+(A+x)*(5-n)*at(n-3))
C=[one]
check('indicial',coeff(0,C),coeff(1,C))
for i in range(1,4):
    base=coeff(i+1,C)
    slope=coeff(i+1,C+[one])-base
    print('compatibility',i,'slope',slope,flush=True)
    if not slope: raise ArithmeticError(i)
    C.append(-base/slope)
    check('power '+str(i),coeff(i+1,C))
# Uncoupled expression at the poles supplies comparison, W=i omega.
F=(L-c)*(L*L-c*c+2*x)-A*B**2*(1+c-2*x-L)
g=L*L+A*B**2+(1-2*x)*L+3*x-15*one/4
check('minus to plus outgoing multiplier',-6*W**3*C[3]+2*x*W**2-(F*F+A*B**2*g*g)/(8*x**3))
print('PASS')
