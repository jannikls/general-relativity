"""Riemann and closed CKY equations in Q(r,y,m,A), then a null polynomial reduction."""
if not __debug__:
    raise RuntimeError("Enable assertions (no -O, -OO or PYTHONOPTIMIZE)")
import sympy as s
from sympy.polys.fields import field
F,r,y,m,A=field('r,y,m,A',s.QQ)
O=F.zero; I=F.one
S=r*r+y*y; R=r*r-2*m*r+A; D=A-y*y
ix=range(4)
def mat(f):return [[f(i,j) for j in ix] for i in ix]
def diag(d):return mat(lambda i,j:d[i] if i==j else O)
def tr(a):return mat(lambda i,j:a[j][i])
def mul(a,b):return mat(lambda i,j:sum(a[i][l]*b[l][j] for l in ix))
def wedge(a,b):return mat(lambda i,j:a[i]*b[j]-b[i]*a[j])
# X=(tau,r,y,psi); d tau=dt-a dphi, d psi=dphi/a
T=[I,O,O,y*y]; Z=[I,O,O,-r*r]
E=[T,[O,I,O,O],[O,O,I,O],Z]
Ei=[[r*r/S,O,O,y*y/S],[O,I,O,O],[O,O,I,O],[I/S,O,O,-I/S]]
g=mul(mul(tr(E),diag([-R/S,S/R,S/D,D/S])),E)
gi=mul(mul(Ei,diag([-S/R,R/S,D/S,S/D])),tr(Ei))
assert mul(g,gi)==diag([I]*4)
def diff(f,i):return f.diff(r) if i==1 else f.diff(y) if i==2 else O
G=[mat(lambda b,c:sum(gi[a][d]*(diff(g[d][b],c)+diff(g[c][d],b)-diff(g[b][c],d)) for d in ix)/2) for a in ix]
J=wedge(T,E[1]); K=wedge(E[2],Z)
H=mat(lambda i,j:r*J[i][j]+y*K[i][j])
# nabla_i H_jk = g_ij xi_k - g_ik xi_j; xi=d_tau
for i in ix:
 for j in ix:
  for k in ix:
   assert diff(H[j][k],i)-sum(G[d][i][j]*H[d][k]+G[d][i][k]*H[j][d] for d in ix)==g[i][j]*g[k][0]-g[i][k]*g[j][0]
print('CKY 64 components PASS; xi = d_tau',flush=True)
pairs=[(i,j) for i in ix for j in ix if i<j]
def riem(i,j,k,l):
    return sum(g[i][a]*(diff(G[a][l][j],k)-diff(G[a][k][j],l)+sum(G[a][k][d]*G[d][l][j]-G[a][l][d]*G[d][k][j] for d in ix)) for a in ix)
B=[[riem(i,j,k,l) for k,l in pairs] for i,j in pairs]
def biv(a):
    return [[a[i][k]*a[j][l]-a[i][l]*a[j][k] for k,l in pairs] for i,j in pairs]
L=biv(Ei)
e=m*r*(r*r-3*y*y)/S**3; f=m*y*(3*r*r-y*y)/S**3
sc=[-R/S,S/R,S/D,D/S]
tab=[]
for n,(i,j) in enumerate(pairs):
    row=[]
    for o,(k,l) in enumerate(pairs):
        z=sum(L[h][n]*B[h][b]*L[b][o] for h in range(6) for b in range(6))
        val=z/(e*sc[i]*sc[j] if n==o else f)
        row.append(int(str(val)))
    tab.append(row)
print('coframe bivector table in order',pairs,tab,flush=True)
assert tab==[list(a) for a in zip(*tab)]
assert all(sum(tab[pairs.index(tuple(sorted((i,j))))][pairs.index(tuple(sorted((i,j))))] for j in ix if j!=i)==0 for i in ix)
assert all(not tab[i][j] or i==j or set(pairs[i]+pairs[j])==set(ix) for i in range(6) for j in range(6))
print('Ricci=0 PASS')
# Unit orthonormal frame (Delta>0), polynomial identities extend rationally.
a,b,c,d,r,y,m=s.symbols('a b c d r y m')
S=r*r+y*y; Q=c*c+d*d; e=r*(r*r-3*y*y); f=y*(3*r*r-y*y)
k=[a,b,c,d]; h=[r*b,r*a,-y*d,y*c]; w=[y*b,y*a,r*d,-r*c]
def reduce(z):return s.rem(s.expand(z),a*a-b*b-c*c-d*d,a)
def inner(p,q):return reduce(sum(p[i]*q[i]*(-1 if i==0 else 1) for i in ix))
assert inner(h,h)==s.expand(S*Q) and inner(w,w)==s.expand(S*Q) and inner(h,w)==0
def project(p,q):
    u=[k[i]*p[j]-k[j]*p[i] for i,j in pairs]
    v=[k[i]*q[j]-k[j]*q[i] for i,j in pairs]
    return s.factor(reduce(sum(u[i]*v[j]*tab[i][j]*(e*(-1 if pairs[i][0]==0 else 1) if i==j else f) for i in range(6) for j in range(6)))/Q**2)
xx=project(h,h);yy=project(w,w);xy=project(h,w)
print('screen numerators after division by Q^2',xx,xy,yy)
assert s.expand(xx+yy)==0 and s.expand(xx**2+xy**2-9*S**5)==0
assert s.expand(xx+s.I*xy+3*(r+s.I*y)**5)==0
print("signed complex phase PASS")
print('unit screen |tidal| = 3 m Carter / Sigma^(5/2) PASS')
