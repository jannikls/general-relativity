"""Khan-Penrose, smooth interaction only. Differential algebra in tangent variables."""
from geometry import *
p,q,c=s.symbols('p q c')
# log coframe lengths for P,Q,x,y
A=(-3*p/4,q/4)
X=(-p/2+c,-q/2)
Y=(-p/2-c,-q/2)
length=[A,A,X,Y]
def d(f,i):
    if i==0:return (1+p*p)*s.diff(f,p)+p*c*s.diff(f,c)
    if i==1:return (1+q*q)*s.diff(f,q)
    return 0
def simp(f):return red(s.rem(s.expand(f),c*c-1-p*p,c))
# all curvature components in orthonormal coframe, stripping exp(-2A)
R=s.zeros(6)
R[0,0]=d(A[1],1)-d(A[0],0)
R[5,5]=X[0]*Y[0]-X[1]*Y[1]
for n in [2,3]:
    for i in [0,1]:
        for j in [0,1]:
            B=length[n]
            R[pairs.index((i,n)),pairs.index((j,n))]=simp(-d(B[i],j)-B[i]*B[j]+A[j]*B[i]+A[i]*B[j]-int(i==j)*(2*i-1)*(-A[0]*B[0]+A[1]*B[1]))
def slot(a,b):
    if a==b:return 0,0
    return pairs.index((min(a,b),max(a,b))),1 if a<b else -1
def get(a,b,k,l):
    i,u=slot(a,b); j,v=slot(k,l)
    return R[i,j]*u*v
gi=s.diag(-1,1,1,1)
for i in I:
    for j in I:check(simp(sum(gi[n,n]*get(n,i,n,j) for n in I)))
E=s.Matrix([[1,1,0,0],[1,-1,0,0],[0,0,1,s.I],[0,0,1,-s.I]])/s.sqrt(2)
C=[simp(f) for f in quartic(R,gi,E)]
assert C[1]==C[3]==0
print('Ricci zero; e^(2A) * quartic',C)
u=C[2]/C[0]; v=C[4]/C[0]
pt={p:s.Rational(3,4),c:s.Rational(5,4),q:s.Rational(5,12)}
val=lambda a:s.factor(s.radsimp(s.simplify(s.sympify(a).subs(pt))))
print('point normalized ratios',val(u),val(v))
assert val(v)!=0 and val(u*u-4*v)!=0
# Differentiate once and twice before evaluation. Normalize all 4 lengths to 1 at point.
def Fjet(f,i=-1,j=-1):
    B=sum((a*b for a,b in zip(f,forms(E))),s.zeros(4))
    def entry(a,b):
        x=B[a,b]
        if x==0 or max(i,j)>1:return 0
        if i<0:return val(x)
        l=length[a][i]+length[b][i]
        t=d(x,i)+x*l
        if j<0:return val(t)
        return val(d(t,j)+t*(length[a][j]+length[b][j]))
    return s.Matrix([[entry(a,b) for b in I] for a in I])
def cyc(a,b,c):return ((a,b,c),(b,c,a),(c,a,b))
def system(f,i=-1):
    B=Fjet(f,i)
    T=s.Matrix([[sum(int(j==n)*B[k,l] for j,k,l in cyc(*tri)) for n in I] for tri in triples])
    G=[Fjet(f,j,i) for j in I]
    rhs=s.Matrix([-sum(G[j][k,l] for j,k,l in cyc(*tri)) for tri in triples])
    return T,rhs
def closure(f):
    T,h=system(f)
    inv=T.inv().applyfunc(val)
    w=(inv*h).applyfunc(val)
    dw=[]
    for i in I:
        if i>=2:dw.append(s.zeros(4,1));continue
        L,b=system(f,i);dw.append((inv*(b-L*w)).applyfunc(val))
    return [val(dw[i][j]-dw[j][i]) for i,j in pairs]
for sign in [1,-1]:
    b=(u+sign*s.sqrt(u*u-4*v))/2
    e=sign*s.sqrt(v)
    for f in [(1,0,b),(1,s.sqrt(2*e-u),e),(1,-s.sqrt(2*e-u),e)]:
        print('factor',list(map(val,f)),flush=True)
        a=closure(f)
        print('d omega',a,flush=True)
        assert any(t.is_zero==False for t in a)
print('six exact nonzero defects')
