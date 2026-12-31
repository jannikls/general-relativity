import sympy as s
from math import comb
from itertools import product,combinations
m,c=s.symbols('m c')
f=[1,0,1];g=[1,0,m]
def mul(a,b):
 return [sum(a[i]*b[j]*comb(2,i)*comb(2,j) for i in range(3) for j in range(3) if i+j==k)/s.Integer(comb(4,k)) for k in range(5)]
p=mul(f,g)
def comm(F,u,j):
 n=len(F)-1
 return c*((n-j)*(p[u]*F[j+1]-p[u+1]*F[j]) if j<n else 0)+c*(j*(p[u+1]*F[j]-p[u+2]*F[j-1]) if j else 0)
def anti(F):
 n=len(F)-1
 H=[[comm(F,0,i) for i in range(n+1)]+[2*comm(F,1,n)-comm(F,2,n-1)],
 [2*comm(F,1,0)-comm(F,0,1)]+[comm(F,2,i) for i in range(n+1)]]
 for i in range(n+1):assert s.expand(H[0][i+1]+H[1][i]-2*comm(F,1,i))==0
 return H
def jet(tag):
 x=s.symbols(tag+'x:4');y=s.symbols(tag+'y:4');u=s.symbols(tag+'u:2')
 A=[mul(x[i:i+3],g) for i in range(2)]
 B=[mul(f,y[i:i+3]) for i in range(2)]
 G=[[A[i][j]+B[i][j]+p[j]*u[i] for j in range(5)] for i in range(2)]
 rel=[G[0][i+1]-G[1][i] for i in range(4)]
 return x,y,u,G,rel
X,Y,U,G,R=jet('a');xx,yy,uu,gg,rr=jet('b')
print('Bianchi',R)
for v in [X,Y,U+X[1:3],U+X[0:4:3]]:
 print(v,s.factor(s.linear_eq_to_matrix(R,v)[0].det()))
W=s.Symbol('W'); H,J,L=map(anti,(f,g,p))
Z=[]
for i in range(2):
 j=1-i
 for a in range(5):
  h=mul(H[i][j:j+3],g)[a]+mul(f,J[i][j:j+3])[a]-L[i][j+a]+(j-i)*W*p[a]
  def cross(x,y,u,x1,y1,u1):
   return mul(x[i:i+3],y1[j:j+3])[a]+mul(x1[j:j+3],y[i:i+3])[a]+u[i]*(mul(x1[j:j+3],g)[a]+mul(f,y1[j:j+3])[a])+u1[j]*(mul(x[i:i+3],g)[a]+mul(f,y[i:i+3])[a])
  h+=cross(X,Y,U,xx,yy,uu)-cross(xx,yy,uu,X,Y,U)
  Z.append(h)
def wedge(E,F):
 return E[0]*F[1]-E[1]*F[0]
# Pairs of six gradient components per primed label
def sv(tag):
 return s.symbols(' '.join(tag+w for w in 'abcdef'))
def conv(tag,X,Y,U,R,G):
 a,b,d,e,h,i=sv(tag)
 eq=list(R)+[G[0][j]-v for j,v in enumerate([a,b,d,e,h])]+[G[1][4]-i]
 return s.solve(eq,X+Y+U)
s0=conv('a',X,Y,U,R,G);s1=conv('b',xx,yy,uu,rr,gg)
p0=s.Matrix(sv('a'));p1=s.Matrix(sv('b'))
def get(t):return s.cancel(t.xreplace(s0|s1))
z0=list(map(get,Z[:5]))
Z0=[s.cancel(z0[i]-p[i]*z0[0]) for i in [1,3,4,2]]
for i,q in enumerate(Z0):
 print('z',i,s.factor(q))
for key,t in s0.items():print(key,s.factor(t))
const={v[2]:(m+1)*(v[0]+v[4]/m)/12 for v in [p0,p1]}|{v[3]:(m+1)*(v[1]+v[5]/m)/12 for v in [p0,p1]}
for i,q in enumerate(Z0):print('mconstant',i,s.factor(q.xreplace(const)))
forms=[list(U),[X[0]+X[2],X[1]+X[3]],[m*Y[0]+Y[2],m*Y[1]+Y[3]]]
rows=[]
for form in forms:
 def v0(t):return [s.diff(s0[t],v) for v in p0]
 def col(t):return [s.diff(t.xreplace(s0),v) for v in p0]
 row=s.Matrix(col(form[1])+[0])-s.Matrix([0]+col(form[0]))
 print('sym',list(row.applyfunc(s.factor)))
 rows.append(row.T)
print('rank',s.Matrix.vstack(*rows).rank())
def phi(v,tag):
 r,t,x,y,a,b=s.symbols(' '.join(tag+w for w in 'rtxyij'))
 return dict(zip(v,[r+5*a,b,x+(m+1)*(r+6*a)/12,y+(m+1)*(t+6*b)/12,m*a,m*(t+5*b)]))
phi0=phi(p0,'a')|phi(p1,'b')
znew=[s.factor(q.xreplace(phi0)) for q in Z0]
for i,q in enumerate(znew):print('new',i,q)
for form in forms: print('form',[s.factor(z.xreplace(s0).xreplace(phi0)) for z in form])
ar,at,ax,ay,ai,aj=s.symbols("ar at ax ay ai aj")
br,bt,bx,by,bi,bj=s.symbols("br bt bx by bi bj")
S,T=s.symbols('S T')
test=znew[-1].subs({ar:S,at:0,br:0,bt:S,ax:T,ay:0,bx:0,by:T})
assert s.cancel(216*(m-1)**2*test-18*c*(m-1)**4+(m+1)*(m*m+14*m+1)*S*S-48*(m*m-10*m+1)*S*T-720*(m+1)*T*T)==0
print('non-null normalized determinant identity passed')
