"""Dense Chebyshev weak pencil, no input files or Jacobi coefficients."""
from flint import fmpq as Q, arb, ctx
from functools import lru_cache
ctx.threads=1
ctx.prec=2048
a,q,w,seed=(Q(*float(t).as_integer_ratio()) for t in
    ('0.8505501030076233','0.061180651533951996','14.577199731347386','-25.02385316272825'))
C=3/(2*q)
h=-(1+q*q)*a*w/(1-q*q)
v=-2*q*a*w/(1-q*q)
def N(l):
    X=l*l-v*v
    g=1/q-2*q
    return ((l-C)*(X-C*C+2))**2-v*v*(X*X+(g*g-2*C*C)*X-g*(3/q**2-2)*l+
           Q(117,16)/q**4-3/q**2-3)
@lru_cache(None)
def moment(j,k):
    # integral of T_j times (1-u^2)^k over [-1,1]
    if j%2: return Q(0)
    if not k: return Q(2,1-j*j)
    return (2*moment(j,k-1)-moment(j-2,k-1)-moment(j+2,k-1))/4
def mass(i,j,k):
    return (moment(i+j,k)+moment(i-j,k))/2
def pos(i,j,k):
    return (mass(i,j-1,k)+mass(i,j+1,k))/2
def cross(i,j):
    # (1-u^2) T_i' = i/2 (T_{i-1}-T_{i+1})
    return h*mass(i,j,2)-i*(mass(i-1,j,1)-mass(i+1,j,1))/2
def signature(n,l):
    # Order all p first, then all q. Exact integrals, positive Gram pencil.
    labels=[(k,i) for k in (1,2) for i in range(n+1-k)]
    def at(k,i,b,j):
        if k!=b: return arb(cross(i,j))
        sign=2*k-3
        return arb((sign*C-l)*mass(i,j,k)+sign*v*pos(i,j,k))
    a=[[at(*z,*t) if i<=j else None for j,t in enumerate(labels)] for i,z in enumerate(labels)]
    neg=0
    for j,row in enumerate(a):
        if row[j]<0: neg+=1
        elif not row[j]>0: raise ArithmeticError(('unresolved pivot',j))
        for i in range(j+1,len(a)):
            f=row[i]/row[j]
            ai=a[i]
            for t in range(i,len(a)): ai[t]-=row[t]*f
    return neg
# A prediction only. Its validity is tested by independently counting at both ends.
center=Q(-2502385316272852400710161933791027473142797411650442727,10**53)
radius=Q(1,10**52)
y=arb(center-radius).union(arb(center+radius))
print('prec',ctx.prec,'N(seed)',arb(N(seed)).str(35),'bracket',y.str(57),flush=True)
if not (N(seed)<0 and N(y)>0): raise ArithmeticError('sign')
for n in (50,70,100):
    pair=tuple(signature(n,center+b*radius) for b in (-1,1))
    print('degree counts',n,n-1,'negative counts',pair,'N(bracket)',N(y).str(36),flush=True)
    if pair!=(n-1,n): raise ArithmeticError('inertia')
