"""Exact first variation in coordinate jets, with a moving bivector frame.
Run with python-flint 0.9.0. No manuscript modules or saved expressions."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys,resource,time
from itertools import product,combinations,permutations
from functools import lru_cache
from flint import fmpq as Q,ctx
from hashlib import sha256
ctx.threads=1
start=time.monotonic()
def report(*s):
    print(*s, "[%.2fs, peak %d KiB]"% (time.monotonic()-start,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//(1024 if sys.platform=="darwin" else 1)),flush=True)
polar='polar' in sys.argv
static='static' in sys.argv
plain='plain' in sys.argv
R=range(4)
unit=(0,0,0,(),())
# q^a s^b v^d times a sorted list of scalar jets and a list of perturbation jets.
# A perturbation jet is (field, u-order, v-order, x-order, y-order).
def addkey(i,j):
    a,b,d,m,h=i
    A,B,D,M,H=j
    return (a+A,b+B,d+D,tuple(sorted(m+M)) if m and M else m or M,
            tuple(sorted(h+H)) if h and H else h or H)
def collect(it):
    out={}
    for k,z in it: out[k]=out.get(k,0)+z
    return P((k,z) for k,z in out.items() if z)
class P(dict):
    def __neg__(a):return P((k,-z) for k,z in a.items())
    def __add__(a,b):
        if not b:return a
        if not a:return asP(b)
        r=P(a)
        for k,z in asP(b).items():
            c=r.get(k,0)+z
            if c:r[k]=c
            else:r.pop(k,None)
        return r
    __radd__=__add__
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return (-a)+b
    def __mul__(a,b):
        if not a or not b:return P()
        if not isinstance(b,P):return P((k,v*b) for k,v in a.items())
        return collect((addkey(i,j),z*w) for i,z in a.items() for j,w in b.items())
    __rmul__=__mul__
    def __pow__(a,n):
        if n<0:
            ((i,z),)=a.items()
            assert not i[3] and not i[4]
            return P({(n*i[0],n*i[1],n*i[2],(),()):z**n})
        if n==0:return one
        if n==1:return a
        return a*(a**(n-1))
def asP(z):return z if isinstance(z,P) else P({unit:Q(z)}) if z else P()
one=asP(1)
def jet(i):return P({(0,0,0,(),((i,0,0,0,0),)):Q(1)})
def var(name):return P({(0,0,0,(name,),()):Q(1)})
q,s,v=[P({tuple(int(i==j) for j in range(3))+((),()):Q(1)}) for i in range(3)]
L=var("L")
t=[var("h"),P()] if polar else [var("a"),var("b")]
def qq(n,i=0):return q if n==i==0 else var("q%d%d"%(n,i))
def f(n=0,b=0,j=0):return var("f%d%d%02d"%(n,b,j))
def shift(h,i,n=1):
    g=list(h);g[i+1]+=n
    return tuple(g)
@lru_cache(None)
def dvname(m,i):
    if i==1 or m=="L" or m.startswith("_"):return P()
    if m in ("a","b","h"):
        if i==0:return P()
        if polar:return -L*s*s if i==2 else P()
        j="ab".index(m)
        return t[i-2]*t[j]-((L*s*s+t[0]**2+t[1]**2)*half if j==i-2 else P())
    n,b=int(m[1]),int(m[2])
    if i==0:
        if static:return P()
        assert n<9
        return qq(n+1,b) if m[0]=="q" else f(n+1,b,int(m[3:]))
    if m[0]=="q":
        j=i-1
        if not b:return qq(n,j)
        return t[j-1]*qq(n,b)+t[b-1]*qq(n,j)-(
            L*s*s*qq(n)+sum(t[k]*qq(n,k+1) for k in range(2)) if b==j else P())
    j=int(m[3:])
    if i==3:return f(n,b,j+1)
    if not b:return f(n,1,j)
    z=L*s*s*f(n)
    for _ in range(j):z=D(z,3)
    return -f(n,0,j+2)-2*z
@lru_cache(maxsize=8000)
def scalarD(k,i):
    a,b,d,m,_=k
    if i==1:return P({(a,b,d-1,m,()):Q(d)}) if d else P()
    r=P()
    if a:
        dq=qq(1) if i==0 and not static else P() if i==0 else qq(0,i-1)
        r+=P({(a-1,b,d,m,()):Q(a)})*dq
    if b and i>=2:r+=P({k:Q(b)})*t[i-2]
    for j,w in enumerate(m):
        r+=P({(a,b,d,m[:j]+m[j+1:],()):Q(1)})*dvname(w,i)
    return r
def D(z,i):
    def parts():
        for (a,b,d,m,h),c in z.items():
            for (A,B,E,M,_),w in scalarD((a,b,d,m,()),i).items():yield (A,B,E,M,h),w*c
            for j,g in enumerate(h):yield (a,b,d,m,tuple(sorted(h[:j]+(shift(g,i),)+h[j+1:]))),c
    return collect(parts())
def pv(z,n):
    # Generalized binomial rule on each polynomial coefficient. The v jet may be negative.
    def parts():
        for (a,b,d,m,H),w in z.items():
            g,=H
            for j in range(d+1):
                if not w:break
                yield (a,b,d-j,m,(shift(g,1,n-j),)),w
                w=w*(d-j)*(n-j)/(j+1)
    return collect(parts())
def mat(fn,ids=R):return [[fn(i,j) for j in ids] for i in ids]
def dot(A,B):return mat(lambda i,j:sum((A[i][k]*B[k][j] for k in range(len(B)) if A[i][k] and B[k][j]),P()),range(len(A)))
def tr(A):return sum((a[i] for i,a in enumerate(A)),P())
def sub(A,B):return mat(lambda i,j:A[i][j]-B[i][j],range(len(A)))
half=Q(1,2)
K=L*q*q+(qq(0,1)**2+qq(0,2)**2)*s**-2
assert all(not D(K,i) for i in [2,3])
for w in (q,s,v,*t,qq(0,1),qq(0,2),f(),f(0,1),f(0,1,1)):
    for i,j in combinations(R,2):assert D(D(w,i),j)==D(D(w,j),i),(w,i,j)
g=mat(lambda i,j:P())
g[0][0]=q*f()+q*q*K*v*v*(-1 if 'wrong' in sys.argv else 1)+2*q*D(q,0)*v
g[0][1]=g[1][0]=q*q
g[2][2]=g[3][3]=s*s
I=mat(lambda i,j:P())
I[0][1]=I[1][0]=q**-2
I[1][1]=-g[0][0]*q**-4
I[2][2]=I[3][3]=s**-2
assert dot(g,I)==mat(lambda i,j:asP(int(i==j)))
vol=q*q*s*s
# Unscaled fields for uu, ux, uy. Use a common scale for both diagonal trace terms.
h=mat(lambda i,j:P())
h[0][0]=jet(0)
h[0][2]=h[2][0]=jet(1)
h[0][3]=h[3][0]=jet(2)
h[2][2]=s*s*(jet(3)+jet(4))
h[3][3]=s*s*(jet(3)-jet(4))
h[2][3]=h[3][2]=s*s*jet(5)
H=dot(I,h)
dI=dot(H,I)
dI=mat(lambda i,j:-dI[i][j])
# Differentiate both inverse metric and Christoffel symbols directly.
def low(A,i,j,k):
    return (D(A[i][k],j)+D(A[i][j],k)-D(A[j][k],i))*half
def conn(A,B):
    return [mat(lambda j,k:sum((A[i][r]*low(B,r,j,k) for r in R if A[i][r]),P())) for i in R]
G=conn(I,g)
U=conn(dI,g)
V=conn(I,h)
dG=[mat(lambda j,k:U[i][j][k]+V[i][j][k]) for i in R]
def curve(i,j,k,l,linear):
    def strand(k,l):
        C=dG if linear else G
        z=D(C[i][l][j],k)
        for r in R:
            z+=C[i][k][r]*G[r][l][j]
            if linear:z+=G[i][k][r]*dG[r][l][j]
        return z
    return strand(k,l)-strand(l,k)
B={a:curve(*a,False) for a in product(R,repeat=4)}
Ric=mat(lambda j,l:sum(B[i,j,i,l] for i in R)-3*L*g[j][l])
assert not any(map(any,Ric)), "background Einstein residual"
W={a:curve(*a,True) for a in product(R,repeat=4)}
T=mat(lambda j,l:sum(W[i,j,i,l] for i in R)-3*L*h[j][l])
S=dot(I,T)
r=tr(S)
# Einstein variation with lower metric as field variable
Ein=dot(S,I)
Ein=mat(lambda i,j:-vol*(Ein[i][j]-r*I[i][j]*half))
E=[Ein[0][0],2*Ein[0][2],2*Ein[0][3],s*s*(Ein[2][2]+Ein[3][3]),s*s*(Ein[2][2]-Ein[3][3]),2*s*s*Ein[2][3]]
pairs=list(combinations(R,2))
six=range(6)
def biv(fn):return mat(lambda i,j:fn(*pairs[i],*pairs[j]),six)
def lift(A):
    return biv(lambda i,j,k,l:A[i][k]*(j==l)+A[j][l]*(i==k)-A[i][l]*(j==k)-A[j][k]*(i==l))
def eps(i,j,k,l):
    a=(i,j,k,l)
    return 0 if len(set(a))!=4 else (-1)**sum(a[i]>a[j] for i,j in pairs)
star=biv(lambda i,j,k,l:vol*sum(I[i][a]*I[j][b]*eps(a,b,k,l) for a,b in permutations(R,2)))
C=biv(lambda i,j,k,l:sum(I[j][a]*B[i,a,k,l] for a in R)-L*((i,j)==(k,l)))
assert {(i,j) for i in six for j in six if C[i][j]}==set(product((3,4),(1,2)))
assert dot(C,C)==mat(lambda i,j:P(),six)
assert dot(star,star)==mat(lambda i,j:asP(-int(i==j)),six)
def delta(i,j,k,l):
    return sum(I[j][a]*W[i,a,k,l]+dI[j][a]*B[i,a,k,l] for a in R)
raw=biv(delta)
# Identify perturbed orthonormal frames by 1 - g^{-1}h/2. Star is then constant.
corr=sub(dot(lift(H),C),dot(C,lift(H)))
ls=lift(S)
Y=mat(lambda i,j:raw[i][j]+(corr[i][j]-ls[i][j])*half+r*Q(int(i==j),6),six)
assert not tr(Y) and dot(star,Y)==dot(Y,star)
dual=dot(star,C)
def pairing(A,B):return sum((A[i][j]*B[j][i] for i in six for j in six if A[i][j]),P())
F=[pairing(A,Y) for A in [C,dual]]
report("Einstein, type N, Weyl trace, moving-frame duality passed",sys.argv[1:])
# Coefficients of epsilon^2 in the scalar action. Exterior square of S contracts S S C.
ss=biv(lambda i,j,k,l:S[i][k]*S[j][l]-S[i][l]*S[j][k])
def cubic(A,z):
    y=sum(A[i][j]*sum(Y[j][k]*Y[k][i] for k in six) for i in six for j in six if A[i][j])
    return vol*(24*y+(0 if plain else 4*r*z-12*pairing(A,ss)))
def euler(action):
    out=[P() for i in range(6)]
    blocks={}
    for (a,b,d,m,h2),w in action.items():
        for g,l in (h2,h2[::-1]):
            z=blocks.setdefault(g,P())
            k=(a,b,d,m,(l,))
            z[k]=z.get(k,0)+w
    for (field,*idx),op in blocks.items():
        for i,k in enumerate(idx):
            for _ in range(k):op=-D(op,i)
        out[field]+=op
    return out
ca,cb=var('_a'),var('_b')
c3=ca*cubic(C,F[0])+cb*cubic(dual,F[1])
E3=euler(c3)
report('Cubic action monomials',len(c3),'Einstein and cubic rows',list(map(len,E)),list(map(len,E3)))
def select(z,g):
    return P((k,w) for k,w in z.items() if k[4][0][0]==g)
def split(z):
    out={}
    for (a,b,d,m,(g,)),w in z.items():
        out.setdefault(g,P())[a,b,d,m,()]=w
    return out
def apply(op,fields,transpose=False):
    out=P()
    cache={}
    def branch(i,j,k,l):
        if (i,j,k,l) in cache:return cache[i,j,k,l]
        if j:z=D(branch(i,j-1,k,l),0)
        elif k:z=D(branch(i,j,k-1,l),2)
        elif l:z=D(branch(i,j,k,l-1),3)
        else:z=fields[i]
        cache[i,j,k,l]=z
        return z
    for (i,u,p,x,y),coef in split(op).items():
        if transpose:
            z=pv(coef*fields[i],p)
            for axis,n in ((0,u),(2,x),(3,y)):
                for _ in range(n):z=D(z,axis)
            out+=z*((-1)**(u+p+x+y))
        else:
            out+=coef*pv(branch(i,u,x,y),p)
    return out
def hermitian(rows):
    for i in range(6):
        for j in range(i+1):
            assert apply(select(rows[i],j),{j:jet(i)},True)==select(rows[j],i),(i,j)
hermitian(E)
hermitian(E3)
def box(z):
    return vol**-1*sum(D(vol*I[i][j]*D(z,j),i) for i,j in product(R,repeat=2) if I[i][j])
def quartic(z,w,Cs):
    a,b,c=Cs
    return 64*vol*(a*z[0]*w[0]+b*z[1]*w[1]+half*c*(z[0]*w[1]+z[1]*w[0]))
c4=[var("_"+x) for x in "ijk"]
c5=[var("_"+x) for x in "lmn"]
E4=euler(quartic(F,F,c4))
E5=euler(quartic(F,list(map(box,F)),c5))
assert not any(E4[:4]+E5[:4])
hermitian(E4)
hermitian(E5)
report('Hessians symmetric, contact constraints zero')
# Triangular inverse of the vacuum constraint matrix, applied at successive orders.
def constrain(fields,forcing):
    for i,g0 in enumerate([3,1,2,0]):
        ((h0,c0),)=split(select(E[i],g0)).items()
        assert h0==(g0,0,2,0,0)
        assert not fields[g0]
        fields[g0]=-pv(c0**-1*(apply(E[i],fields)+forcing[i]),-2)
    assert all(not (apply(E[i],fields)+forcing[i]) for i in range(4))
    return fields
physical=[4,5]
base=constrain([P()]*4+[jet(i) for i in physical],[P()]*6)
lin=[apply(row,base) for row in E3]
response=constrain([P()]*6,lin)
quad=[apply(row,response) for row in E3]
second=constrain([P()]*6,quad)
def schur(fields,source):
    out={}
    for i in physical:
        norm=split(E[i])[i,1,1,0,0]
        out[i]=pv(norm**-1*(apply(E[i],fields)+source[i]),-1)
    return out
free=schur(base,[P()]*6)
first=schur(response,lin)
sq=schur(second,quad)
algebraic=schur([P()]*6,E4)
dressed=schur([P()]*6,E5)
report("Vacuum, first and second Schur rows",*[list(map(len,r.values())) for r in [free,first,sq]])
def reduce_u(row,mods):
    # Right division by the recursively corrected evolution equation.
    while any(k[4][0][1] for k in row):
        order=max(k[4][0][1] for k in row)
        quotient=P(((a,b,d,m,(shift(g,0,-1),)),z) for (a,b,d,m,(g,)),z in row.items() if g[1]==order)
        row-=apply(quotient,mods)
        assert all(k[4][0][1]<order for k in row)
    return row
def degree(z,n):
    return P((k,w) for k,w in z.items() if sum(x in ('_a','_b') for x in k[3])==n)
V1={i:reduce_u(first[i],free) for i in physical}
corrected={i:free[i]+V1[i] for i in physical}
V2={i:degree(reduce_u(first[i]+sq[i],corrected),2) for i in physical}
V5={i:reduce_u(dressed[i],free) for i in physical}
for rows,p in ((V1,1),(algebraic,3))+(() if plain else ((V2,3),)): 
    assert all(set(split(rows[i]))=={(j,0,p,0,0) for j in physical} for i in physical)
report("Checked support. Normal-form row sizes",*[list(map(len,r.values())) for r in [V1,V2,algebraic,V5]])
# Cross-host identity of every rational coefficient after operator reduction.
fingerprint=sha256()
for op in (free,V1,V2,algebraic,V5):
    for i in physical:
        fingerprint.update((str(i)+" "+repr(sorted(op[i].items()))+"\n").encode())
print("operator sha256",fingerprint.hexdigest())
# Direct back-substitution and right-ideal check for all six equations.
for num in range(6):
    assert not (apply(E[num],base) - (asP(0) if num<4 else split(E[num])[num,1,1,0,0]*pv(free[num],1)))
    for fields,forcing in ((response,lin),(second,quad)):
        if num<4:assert not (apply(E[num],fields)+forcing[num])
    if num>=4:
        mod={i:free[i]+V1[i]+V2[i] for i in physical}
        rem=reduce_u(free[num]+first[num]+sq[num],mod)
        assert not any(degree(rem,n) for n in range(3))
# In the divergence of E^{ab}, after imposing the six rows only a v slot survives.
# Connection coefficients needed to propagate that triangular constraint.
assert not any(G[i][1][1] for i in R)
assert not any(G[i][1][j] for i in (0,2,3) for j in (1,2,3))
assert not sum(G[i][i][1] for i in R)
report("Six-row back-substitution through order two and Bianchi connection checks PASS")
def entry(A,i,j,p):return split(A[4+i])[4+j,0,p,0,0]
def coefficient(y,name,n=1):
    return P(((a,b,d,tuple(j for j in m if j!=name),h),w) for (a,b,d,m,h),w in y.items() if m.count(name)==n)
if __name__=="__main__":
    print('F:',F)
    for row in physical:print('free',row,free[row])
    for y in [entry(V1,0,0,1),entry(V1,0,1,1),entry(V2,0,0,3)]:print('pure even',coefficient(y,'_a',2 if any(k[3].count('_a')==2 for k in y) else 1))
