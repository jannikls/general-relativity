"""Periodic constant-curvature links. Check all distinct plaquettes with complex Arb."""
from flint import arb,acb,acb_mat,ctx
import platform,sys
ctx.prec=int(sys.argv[1])
print(platform.node(),ctx.prec)
pi=arb.pi()
def ph(x):return acb(0,2*pi*x).exp()
def check(n,N):
 r=n-1
 I=acb_mat([[int(i==j) for j in range(n)] for i in range(n)])
 P,Q=I,I
 if r==2:
  P=acb_mat([[1,0,0],[0,0,1j],[0,1j,0]])
  Q=acb_mat([[1,0,0],[0,1j,0],[0,0,-1j]])
 def D(t):
  return acb_mat([[ph(t*(r if i==0 else -1)/n) if i==j else 0 for j in range(n)] for i in range(n)])
 def adj(A):return acb_mat([[A[j,i].conjugate() for j in range(n)] for i in range(n)])
 def near(A):
  for i in range(n):
   for j in range(n):assert abs(A[i,j])<arb('1e-50')
 w=ph(-arb(1)/n)
 tot=arb(0)
 for xy in (True,False):
  L=N;M=r*N if xy else N
  t=arb(1) if xy else -arb(1)/r
  u=I if xy else P;v=I if xy else Q
  X=[D(-t*y/M)*u for y in range(M)]
  Y=[D(t*x/(L*M)) for x in range(L)]
  for A in X+Y+[v]:
   near(A*adj(A)-I)
   assert abs(A.det()-1)<arb('1e-50')
  for x in range(L):
   for y in range(M):
    a=X[y] if x==L-1 else I
    c=X[(y+1)%M] if x==L-1 else I
    b=Y[(x+1)%L]*(v if y==M-1 else I)
    d=Y[x]*(v if y==M-1 else I)
    F=a*b*adj(c)*adj(d)
    if x==L-1 and y==M-1:F=F*w
    near(F-D(t/(L*M)))
    tot+=(1-sum(F[i,i].real for i in range(n))/n)*(N*N if xy else r*N*N)
 # All mixed links commute since plane links are scalar on the r-block.
 assert tot<4*pi*pi/n**2
 print(n,N,tot.str(19),'upper',(4*pi*pi/n**2).str(15))
for n in (2,3):
 for N in (2,3,4,6,8,16):check(n,N)
print('PASS torons')
