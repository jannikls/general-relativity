import sympy as s
import lin as L
from itertools import combinations
h=s.Symbol('h')
f=s.Matrix(s.symbols('U:4'))
d=s.Matrix(4,4,s.symbols('b:16'))
q=s.Matrix(s.symbols('q:4'))
I=range(4)
sw=[2,3,0,1]
p=list(combinations(I,2))
# homogeneous coefficient matrix after a=b=1, F=I
a=s.eye(4)
gs=[1,0,0,1]
def rows(g):
 return [g[i,j]-g[j,i] for i,j in p]
def block(g):
 z=s.zeros(4,4)
 for i in I:
  for j in I:
   z[i,j]=g(i,j)
 return z
P=rows(d)+rows(block(lambda i,j:d[i,sw[j]]))
P+=rows(block(lambda i,j: -h*d[i,sw[j]]-gs[sw[j]]*q[i] if j<2 else d[i,sw[j]]))
P+=rows(block(lambda i,j: -h*d[i,sw[j]]-gs[sw[j]]*q[i] if j>=2 else d[i,sw[j]]))
P+=[q[i]+h*(d[i,0]+d[i,3]) for i in I]
M=s.linear_eq_to_matrix(P,list(d)+list(q))[0]
r=M.T.rref()[1]
print('row set',r,len(r))
print('det',s.factor(M[list(r),:].det(method='domain-ge')))
print('exceptional h=-1 symbol',M.subs(h,-1).rank())
print('exceptional h=-1 constant symbol',M[:,:16].subs(h,-1).rank())
print('left kernel',len(M.T.nullspace()))
assert s.factor(M[list(r),:].det(method='domain-ge'))==h**3*(1+h)**3
with open('rank.dat','w') as stream:
 for value in (s.Rational(3),s.Rational(7,11),s.Rational(-4,3)):
  print(value,*M[list(r),:].subs(h,value),file=stream)
