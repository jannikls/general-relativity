"""Rebuild both curvature systems using raw directional alpha derivatives."""
from rat import *
import sys
Y=setup('m t v s a b g j '+' '.join('H%d'%i for i in range(10))+' '+' '.join('A%d'%i for i in range(16)))
m,t,v,s,a,b,g,j=Y[:8]
A=Y[4:8]
unit=asF(1)
O=asF(0)
eta=[unit,O,O,unit]
H0=list(combinations_with_replacement(I,2))
H=[[Y[8+H0.index(tuple(sorted((i,j))))] for j in I] for i in I]
Hfree=[12,14,15,16,17]
dA=[Y[18+4*i:22+4*i] for i in I]
md=12*m*t/(m-1)
L=s/2-6*t/(m-1)
P=[unit,O,(m+1)/6,O,m]
C=((m+1)*(m*m+14*m+1)*s*s-48*(m*m-10*m+1)*s*t-720*(m+1)*t*t)/(18*(m-1)**4)
ops=[[u*md,u*v,O,O]+dA[i] for i,u in enumerate(eta)]
G=[]; D=[]
for i in I:
 U=i//2;h=i%2
 x,y=A[h],A[2+h]
 goal=[5*x+s*(1-h),y,(1-h)*t+P[2]*((1-h)*s+6*x)/2,h*t+P[2]*(h*s+6*y)/2,m*x,m*(h*s+5*y)]
 rhs=[goal[U+l]-(L*eta[i]+3*A[i])*b0-b0.diff(ops[i]) for l,b0 in enumerate(P)]
 diag=rhs[0]/4
 off=(rhs[3]-3*P[2]*rhs[1])/(m-9*P[2]**2)
 low=rhs[1]-3*P[2]*off
 Gi=[[diag,off],[low,-diag]]
 for z in range(5):
    assert not rhs[z]-((4-2*z)*diag*P[z]+((4-z)*off*P[z+1] if z<4 else O)+(z*low*P[z-1] if z else O))
 G.append(Gi)
 D.append([[H[i][2*y+x]-Gi[y][x] for y in range(2)] for x in range(2)])
print('connection verified on all Weyl slots')
def tensor(i,j,z):
 return int(j%2==z%2)*G[i][j//2][z//2]+int(j//2==z//2)*D[i][j%2][z%2]
B={(i,j):[tensor(i,j,z)-tensor(j,i,z) for z in I] for i,j in pairs}
def curl(d,V,i,j):
 return V[j].diff(d[i])-V[i].diff(d[j])+sum(c*w for c,w in zip(B[i,j],V))
def omega(d,conn,i,j,a,b):
 V=[g[a][b] for g in conn]
 return curl(d,V,i,j)+sum(conn[i][a][h]*conn[j][h][b]-conn[j][a][h]*conn[i][h][b] for h in range(2))
def adjust(P,r,a,b):
 return (2*b-1)*P[r+a+1-b]
eqs=[curl(ops,A,i,j) for i,j in pairs]
eqs+=[D[i][0][0]+D[i][1][1]+C.diff(ops[i])/C-L*eta[i]-3*A[i] for i in I]
eqs+=[omega(ops,G,i,j,a,b)-(j%2-i%2)*C*adjust(P,i//2+j//2,a,b) for i,j in pairs for a,b in [(0,1),(1,0),(0,0)]]
sol,res=reduce_rows(eqs,Y,list(range(18,34))+[8,9,10,11,13])
target=(m+1)**3*s**3-54*(m-1)**2*t*s*s-(1080*m+432)*t*t*s+4320*t**3+54*(m-1)**2*v*s
assert len(sol)==21 and res
for f in res:
 assert not (18*(m-1)**2*((m+1)*s+12*t)*f)**2-target**2
 print('shape compatibility quotient',f/target)
assert not G[0][0][1] and not G[1][0][1]+((m+1)*s+12*t)/(3*(m-1)**2)
assert not any(B[0,1][l]-G[0][0][1]*int(l==3)+G[1][0][1]*int(l==2) for l in [2,3])
N=setup('k q a b g j U V W Y Z '+' '.join('r%d'%i for i in range(25)))
k,q,a,b,g,j,U,V,W,YY,Z=N[:11]
O=asF(0);unit=asF(1)
dk=(k*k-1)*(k-q)/2
dq=(27*k**3-63*k*k*q+42*k*q*q-27*k-10*q**3+27*q)/18
P9=9*k**3-18*k*k*q+5*k*q*q-9*k+12*q
mm=(k+1)/(k-1);tt=(q-k)/(6*(k-1))
vv=tt.diff([dk,dq])
T=[mm,tt,vv,unit,a,b,g,j]+[O]*26
for l,f in zip(Hfree,N[6:11]):T[l]=f
for l,f in sol.items():T[l]=f.sub(T)
assert not C.sub(T)+(k-1)*P9/36 and not target.sub(T)
assert not any(f.sub(T) for f in eqs)
assert not mm.diff([dk,dq])-md.sub(T)
print('back substitution verified on 28 rows')
B={ij:[z.sub(T) for z in vs] for ij,vs in B.items()}
D=[[[z.sub(T) for z in r] for r in d] for d in D]
ops=[[dk*int(i in (0,3)),dq*int(i in (0,3))]+T[18+4*i:22+4*i]+N[11+5*i:16+5*i] for i in I]
print('alpha derivative sizes',[[len(z.a) for z in row[2:6]] for row in ops])
if __name__=='__main__':
 import aligned_test
 aligned_test.test(N,ops)
 import brackets
 brackets.test(N,ops,D,B,omega,curl,adjust,P9)
