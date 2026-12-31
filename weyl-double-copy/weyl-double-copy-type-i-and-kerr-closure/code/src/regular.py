import flint,pickle
import sympy as sp
from itertools import product,combinations_with_replacement
from fr import *
N=Ctx(('k','q','a','b','g','j','U','V','W','Y','Z')+tuple(f'r{i}' for i in range(25)))
def get(file):
 return [FR(N,N.c.from_dict(u),N.c.from_dict(v)) for u,v in pickle.load(open(file,'rb'))]
all0=get('jet.pkl');eq=all0[:-44];OP=[all0[-44:][i*11:i*11+11] for i in range(4)]
r=get('rem.pkl');Q=r[0]
print('Q',len(Q.n),Q.d)
def point(ls):
 gs=ls+[0]*(36-len(ls))
 def ev(f):return sp.Rational(int(f.n(*gs)),int(f.d(*gs)))
 A=sp.Matrix([[ev(f.diff(i)) for i in range(11,36)] for f in eq])
 print('A',A.rank())
 return A,ev
fresh=[der(o,Q) for o in OP]
def sample():
 for pre in ([2,4,0,0,0,0,0,0,0,0,0],[2,4,1,-1,3,2,0,1,2,3,4],[2,3,1,1,0,0,0,1,1,1,1]):
  num=lambda xs:int(Q.n(*(xs+[0]*25)))
  at=num(pre)
  den=num(pre[:6]+[1]+pre[7:])-at
  if not den:continue
  x=pre[:6]+[sp.Rational(-at,den)]+pre[7:]
  def ev(f):
   def E(p):
    z=0
    for ix,c in p.to_dict().items():
     if any(ix[11:]):continue
     z+=int(c)*sp.prod(a**int(i) for a,i in zip(x,ix[:11]) if i)
    return z
   return sp.Rational(E(f.n),E(f.d))
  assert ev(Q)==0
  mat=sp.Matrix([[ev(f.diff(i)) for i in range(11,36)]+[-ev(f)] for f in eq+fresh])
  print('point',x,'rank before',mat[:-4,:-1].rank(),mat[:-4,:].rank(),'after',mat[:,:-1].rank(),mat.rank())
  if mat[:,:-1].rank()!=25:continue
  rows=list(mat[:,:-1].T.rref()[1]);M=mat[rows,:-1]
  print('rows',rows,'det',M.det(method='domain-ge'))
  if mat.rank()!=25:continue
  sol=M.inv()*mat[rows,-1]
  print('unique solution',list(sol))
  assert mat[:,:-1]*sol==mat[:,-1]
  return x,sol,rows
x,sol,rows=sample()
from itertools import combinations
def at(f):
 def ev(p):
  return sum(int(c)*sp.prod(a**int(i) for a,i in zip(x+list(sol),ix) if i) for ix,c in p.to_dict().items())
 return sp.Rational(ev(f.n),ev(f.d))
allrows=eq+fresh
J=sp.Matrix([[at(f.diff(i)) for i in range(36)] for f in allrows])
DX=sp.Matrix([[at(z) for z in row] for row in OP])
DL=-J[rows,11:].inv()*J[rows,:11]*DX.T
L=J[:,:11]*DX.T+J[:,11:]*DL
print('differentiated system nonzero residuals',sum(z!=0 for z in L))
br=list(map(at,get('br.pkl')))
defect=[]
for ix,(i,l) in enumerate(combinations(range(4),2)):
 for r0 in range(5):
  h=DL[5*l+r0,i]-DL[5*i+r0,l]+sum(br[ix*4+j]*DX[j,6+r0] for j in range(4))
  if h!=0:defect.append(((i,l,r0),h))
print('H commutator residuals',len(defect),'of 30, first',defect[0])
assert defect
with open('balls.dat','w') as stream:
 def write(mat):print(*mat,file=stream)
 write([25,5])
 write(J[rows,11:]);write(J[rows,11:].det(method='domain-ge') for _ in range(1))
 write((J[rows,11:]*sp.Matrix(sol)).row_join(-J[rows,:11]*DX.T))
 write(br[:4]);write([defect[0][1]])
# A second witness away from the proportional-gradient locus
if __name__=='__main__':
 code=open('regular.py').read().split('# A second witness')[0]
 code=code.replace('[2,4,0,0,0,0,0,0,0,0,0],','').split("with open('balls.dat'")[0]
 print('transverse sample')
 exec(code)
