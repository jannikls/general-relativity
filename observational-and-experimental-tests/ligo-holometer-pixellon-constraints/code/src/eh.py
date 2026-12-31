"""Full 4-coordinate diagonal-metric test. Time-only perturbation control uses a TT polarization."""
import sympy as s
t,x,y,z,e=s.symbols('t x y z eps')
q=(t,x,y,z)
p=s.Function('phi')(*q)
I=range(4)
D=lambda a,i:s.diff(a,q[i])
def expand(g):
 def christ(i,j,k):
  return ((D(g[i],j) if i==k else 0)+(D(g[i],k) if i==j else 0)-(D(g[j],i) if j==k else 0))/(2*g[i])
 C=[[[christ(i,j,k) for k in I] for j in I] for i in I]
 def ric(i,j):
  return sum(D(C[a][i][j],a)-D(C[a][a][i],j)+sum(C[b][a][b]*C[a][i][j]-C[b][j][a]*C[a][i][b] for b in I) for a in I)
 R=s.Matrix(4,4,ric)
 scalar=sum(R[i,i]/g[i] for i in I)
 G1=(R-s.diag(*g)*scalar/2).diff(e).subs(e,0).applyfunc(s.expand)
 bulk=s.sqrt(-s.prod(g))*scalar
 return G1,s.expand(bulk.diff(e).subs(e,0)),s.expand(bulk.diff(e,2).subs(e,0)/2)
lap=sum(D(D(p,i),i) for i in range(1,4))
v=D(p,0)
d=sum(D(p,i)**2 for i in range(1,4))
target=(-3*v**2+d)/2
div=3*D(p*v,0)/2+sum(D(p*D(p,i),i) for i in range(1,4))
for sign in [1,-1]:
 G,A,B=expand([-sign]+[sign*(1-e*p)]*3)
 print('metric sign multiplier',sign,'fixed curvature convention')
 print('density linear',A,'quadratic',B)
 assert s.expand(sign*B-target-div)==0
 assert s.expand(sign*A+3*D(v,0)-2*lap)==0
 assert G[0,0]==lap
 for i in range(1,4):
  assert G[0,i]==D(v,i)
  for j in range(1,4):
   assert s.expand(G[i,j]-D(D(p,i),j)/2-(D(v,0)-lap/2 if i==j else 0))==0
 print('G1',G)
 assert s.expand(-p*sum(G[i,i] for i in range(1,4))-p*(lap-3*D(v,0)))==0
 print('EH identity and h.G verified')
u=s.Function('u')(t,z)
G,A,B=expand([-1,1+e*u,1-e*u,1])
print('TT raw density',B)
assert s.expand(B-(D(u,0)**2-D(u,3)**2)/2+2*D(u*D(u,0),0)-2*D(u*D(u,3),3))==0
print('TT positive kinetic verified')
