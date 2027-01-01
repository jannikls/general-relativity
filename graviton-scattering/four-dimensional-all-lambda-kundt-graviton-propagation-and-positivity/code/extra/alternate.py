"""Remote only. Reuse geometry's differential ring and gauge. Compute lowered curvature,
coordinate Hodge variation, action and adjoint pullback by different formulas."""
if not __debug__: raise SystemExit('Normal mode required for imported code')
import geometry as z
from geometry import P,Q,one,half,D,jet,q,s,v,L,f,qq,ca,cb,t,g,h,I,vol,R,six,pairs
from itertools import product
from functools import cache
from math import comb
def test(condition,detail):
    if not condition: raise ArithmeticError(detail)
def m4(fn):return [[fn(i,j) for j in R] for i in R]
def m6(fn):return [[fn(i,j,k,l) for k,l in pairs] for i,j in pairs]
def mm(a,b):
    return [[sum((p*r for p,r in zip(row,col)),P()) for col in zip(*b)] for row in a]
def trace(a):return sum(r[i] for i,r in enumerate(a))
def contract(a,b):return sum(a[i][j]*b[j][i] for i,j in product(six,repeat=2))
di=mm(mm(I,h),I)
di=m4(lambda i,j:-di[i][j])
# Christoffel of first kind and metric second derivative form
@cache
def gam(e,i,j,k):
    b=(g,h)[e]
    return half*(D(b[j][i],k)-D(b[j][k],i)+D(b[i][k],j))
@cache
def low(e,a,b,c,d):
    k=(g,h)[e]
    def branch(c,d):
        ans=half*(D(D(k[a][d],b),c)-D(D(k[b][d],a),c))
        for i,j in product(R,repeat=2):
            for l in range(e+1):
                for m in range(e-l+1):
                    ans+=(I,di)[e-l-m][i][j]*gam(l,i,a,d)*gam(m,j,b,c)
        return ans
    return branch(c,d)-branch(d,c)
@cache
def raised(e,a,b,c,d):
    return sum((I,di)[l][a][i]*(I,di)[m][b][j]*low(e-l-m,i,j,c,d)
               for i,j in product(R,repeat=2) for l in range(e+1) for m in range(e-l+1))
def ric(e):return m4(lambda j,l:sum(raised(e,i,j,i,l) for i in R))
test(ric(0)==m4(lambda i,j:3*L*(i==j)),'background')
S=ric(1)
test(S==z.S,'Ricci')
r=trace(S)
C=m6(lambda i,j,k,l:raised(0,i,j,k,l)-L*((i,j)==(k,l)))
Y=m6(lambda i,j,k,l:raised(1,i,j,k,l)+r*Q(int((i,j)==(k,l)),6)
     -half*(S[i][k]*(j==l)+S[j][l]*(i==k)-S[i][l]*(j==k)-S[j][k]*(i==l)))
test(C==z.C,'C')
def epsilon(i,j,k,l):
    a=i,j,k,l
    if len(set(a))!=4:return 0
    return (1 if (sum(a[u]>a[w] for u,w in pairs)%2==0) else -1)
def dual(e):
    return m6(lambda i,j,k,l:vol*sum(epsilon(a,b,k,l)*(I,di)[m][i][a]*(I,di)[n][j][b]*
                 (one if m+n==e else trace(mm(I,h))*half)
                 for a,b in product(R,repeat=2) for m in range(e+1) for n in range(e-m+1)))
star,ds=dual(0),dual(1)
test(star==z.star,'star')
SC=mm(star,C)
T=[C,SC]
Z=[contract(A,Y) for A in T]
test(Z==z.F,'scalar variations')
YY=mm(Y,Y)
# odd coefficient is tr(star (CYY+YCY+YYC)+dstar CYC)
even=24*contract(C,YY)
odd=8*(2*contract(SC,YY)+contract(mm(Y,star),mm(Y,C))+contract(mm(ds,C),mm(Y,C)))
def full(A,a,b,c,d):
    if a==b or c==d:return P()
    return A[pairs.index(tuple(sorted((a,b))))][pairs.index(tuple(sorted((c,d))))]*(-1 if (a>b)!=(c>d) else 1)
def tune(A,Z):
    return 4*r*Z-6*sum(full(A,a,b,c,d)*S[c][a]*S[d][b] for a,b,c,d in product(R,repeat=4))
act=vol*(ca*(even+tune(C,Z[0]))+cb*(odd+tune(SC,Z[1])))
test(act==z.c3,'cubic density')
print('PASS lower-index curvature, coordinate dual with dstar and full Ricci contractions',len(act))
# Form Euler derivative by varying one slot at a time, grouping by jet only.
def grad(act):
    parts={}
    for (a,b,c,m,w),val in act.items():
        for i in (0,1):
            parts.setdefault(w[i],[]).append(((a,b,c,m,(w[1-i],)),val))
    ret=[P() for _ in range(6)]
    for (field,*counts),lst in parts.items():
        temp=z.collect(lst)
        for i in reversed(R):
            for _ in range(counts[i]): temp=-D(temp,i)
        ret[field]+=temp
    return ret
B=grad(act)
test(B==z.E3,'Euler cubic')
quart=64*vol*(z.c4[0]*Z[0]**2+z.c4[1]*Z[1]**2+z.c4[2]*Z[0]*Z[1])
Q4=grad(quart)
test(Q4==z.E4 and not any(Q4[:4]),'quartic constraints')
test(all(hh[0][1:]==(0,4,0,0) for row in Q4[4:] for *_,hh in row),'quartic p4')
ein=mm(S,I)
E=grad(-vol*half*sum(h[i][j]*(ein[i][j]-half*r*I[i][j]) for i,j in product(R,repeat=2)))
test(E==z.E,'Einstein Hessian')
print('PASS Einstein quadratic action, Euler rows, quartic zero auxiliary block and p^4')
# Independent normal ordering using explicit binomial coefficients.
def pwr(op,k):
    if k>=0:
        for i in range(k):op=D(op,1)
        return op
    def terms():
        for (a,b,d,m,((i,u,p,x,y),)),val in op.items():
            fall=1
            for j in range(d+1):
                yield (a,b,d-j,m,((i,u,p+k-j,x,y),)),val*((-1)**j*comb(j-k-1,j)*fall)
                fall*=d-j
    return z.collect(terms())
def unpack(op):
    b={}
    for (a,e,d,m,(idx,)),val in op.items():b.setdefault(idx,P())[a,e,d,m,()]=val
    return b
def evaluate(op,fields,ad=None):
    total=P()
    for (i,u,p,x,y),c in unpack(op).items():
        if ad is not None and i!=ad:continue
        w=fields[i] if ad is None else c*fields
        for axis,count in ((3,y),(2,x),(0,u)):
            for _ in range(count):w=D(w,axis)
        w=pwr(w,p)
        total+=w*c if ad is None else w*(-1)**((u+p+x+y)%2)
    return total
def lift(rhs,initial):
    values=[P() for _ in R]+initial
    for i,index in enumerate((3,2,1,0)):
        eq=(0,2,1,3)[i]
        factor=unpack(E[eq])[index,0,2,0,0]
        values[index]=pwr((rhs[eq]-evaluate(E[eq],values))*factor**-1,-2)
    test(all(evaluate(E[i],values)==rhs[i] for i in R),'constraint residual')
    return values
phys=[4,5]
base=lift([P()]*4,list(map(jet,phys)))
source=[evaluate(row,base) for row in B]
resp=lift([-w for w in source],[P(),P()])
source2=[evaluate(row,resp) for row in B]
# With A the Einstein Hessian and U the free lift, U^* A has zero auxiliary columns.
# Hence U^* B U and U^* B response replace a second constraint solve.
def pull(F):
    return {i:pwr(sum(evaluate(base[k],F[k],i) for k in range(6))*Q(1,2)*s**-2,-1) for i in phys}
G=pull([evaluate(row,base) for row in E])
P1=pull(source)
P2=pull(source2)
test((G,P1,P2,pull(Q4))==(z.free,z.first,z.sq,z.algebraic),'adjoint pullback')
print('PASS adjoint lift, coefficient 2 s^2 p, alternative p inverse')
# Replace time jets by recursively differentiating the evolution, retaining <=2 in couplings.
def trunc(op,n):
    return P((k,w) for k,w in op.items() if k[3].count('_a')+k[3].count('_b')<=n)
def evolve(op,order,change):
    @cache
    def time(i,n):
        if not n:return jet(i)
        if n==1:return D(jet(i),0)-G[i]-change[i]
        return project(D(time(i,n-1),0))
    def project(op):
        out=P()
        for (i,u,p,x,y),c in unpack(op).items():
            w=time(i,u)
            for _ in range(x):w=D(w,2)
            for _ in range(y):w=D(w,3)
            out+=trunc(c*pwr(w,p),order)
        return out
    return project(op)
first={i:evolve(P1[i],1,{j:P() for j in phys}) for i in phys}
second={i:evolve(P1[i]+P2[i],2,first)-first[i] for i in phys}
test(first==z.V1 and second==z.V2,'time jet evolution')
print('PASS direct time-jet substitution through degree two, both parities',z.polar,z.static)
