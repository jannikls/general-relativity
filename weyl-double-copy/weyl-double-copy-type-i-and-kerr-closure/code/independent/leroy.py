"""Recompute in the coordinate basis (r,u,z,w), projecting curvature only at the end."""
from rat import *
r,L,M,A,B,s,t,Q,z,w=setup('r L M A B s t Q z w')
zero=asF(0)
vel=[[1,0,0,1,1,0,0,0,0,0],[0]*10,[0,0,B-r,0,t,0,t,Q,1,0],[0,A-r,0,s,0,s,0,Q,0,1]]
D=lambda i,f:asF(f).diff(vel[i])
def mat(n,fn):return [[asF(fn(i,j)) for j in range(n)] for i in range(n)]
def tr(g):return list(zip(*g))
def mm(*args):
 a=args[0]
 for b in args[1:]:a=[[sum(x*y for x,y in zip(row,col)) for col in tr(b)] for row in a]
 return a
def equal(g,h):assert not any(g[i][j]-h[i][j] for i,j in product(range(len(g)),repeat=2))
S=mat(4,lambda i,j: [ -1,-1,1,1][i] if j==i^1 else 0)
co=[[1,Q/A/B,Q*L/A/B,Q*M/A/B],[0,1,L,M],[0,0,B,0],[0,0,0,A]]
E=[[1,0,0,0],[-Q/A/B,1,0,0],[0,-L/B,1/B,0],[0,-M/A,0,1/A]]
g=mm(tr(co),S,co)
inv=mm(tr(E),S,E)
equal(mm(g,inv),mat(4,lambda i,j:int(i==j)))
C={(a,b,c):(D(b,g[a][c])+D(c,g[a][b])-D(a,g[b][c]))/2 for a,b,c in product(I,repeat=3)}
def lower(a,b,c,d):
 return D(c,C[a,b,d])-D(d,C[a,b,c])+sum(inv[i][j]*(C[i,a,d]*C[j,b,c]-C[i,a,c]*C[j,b,d]) for i,j in product(I,repeat=2))
R=mat(6,lambda i,j:lower(*pairs[i],*pairs[j]))
equal(R,tr(R))
assert all(not f.a or not f.a%Q.a for row in R for f in row)
def wedge(i,j):
 a,b=pairs[i]; c,d=pairs[j]
 return E[a][c]*E[b][d]-E[b][c]*E[a][d]
W=mat(6,wedge)
R=mm(W,R,tr(W))
def comp(i,j,k,l):
 if i==j or k==l:return zero
 if j<i:return -comp(j,i,k,l)
 if l<k:return -comp(i,j,l,k)
 return R[pairs.index((i,j))][pairs.index((k,l))]
Ric=mat(4,lambda i,j:sum(S[a][b]*comp(a,i,b,j) for a,b in product(I,repeat=2)))
print('coordinate Riemann 36 symmetric, zero at Q=0. frame Ricci',Ric)
assert not Ric[0][1]-2*Q/A**2/B**2
assert not sum(S[i][j]*Ric[i][j] for i,j in product(I,repeat=2))
def form(A,s):
 m=mat(4,lambda i,j:{(0,1):1,(2,3):-1,(1,3):1-s/A}.get((i,j),0)/A**2)
 return mat(4,lambda i,j:m[i][j]-m[j][i])
f,fb=form(A,s),form(B,t)
conj=[0,1,3,2]
stress=mm(f,S,tr(mat(4,lambda i,j:fb[conj[i]][conj[j]])))
equal(Ric,mat(4,lambda i,j:2*Q*stress[i][j]))
fc=mm(tr(co),f,co)
for i,j,k in combinations(I,3):
 assert not sum(D(a,fc[b][c])+int(a==3)*fc[b][c] for a,b,c in [(i,j,k),(j,k,i),(k,i,j)])
# divergence in coordinates, sqrt(-g) up to constant is A B
raised=mm(inv,fc,inv)
for j in I:
 assert not sum(D(i,A*B*raised[i][j])+int(i==3)*A*B*raised[i][j] for i in I)
def weyl(i,j,k,l):
 return comp(i,j,k,l)-(S[i][k]*Ric[j][l]-S[j][k]*Ric[i][l]-S[i][l]*Ric[j][k]+S[j][l]*Ric[i][k])/2
P=[weyl(*idx) for idx in [(0,2,0,2),(0,1,0,2),(0,2,3,1),(0,1,3,1),(1,3,1,3)]]
x=s/A
scale=Q/A**3/B
assert not any(v-scale*u for u,v in zip([0,0,2,3*x-2,1-4*x+3*x**2],P))
assert not 3*P[2]*P[4]-2*P[3]**2+2*scale**2
for xi in [(1-x)/2,(1-3*x)/6]:
 assert not P[4]+4*xi*P[3]+6*xi**2*P[2]
assert not f[1][3]+(1-x)/2*(f[1][0]+f[2][3])
print('Einstein Maxwell equations and both alignments, II',P)
J=mat(4,lambda i,j:D(j,[r,asF(0),r*z+M,r*w+L][i]))
J[1]=[z*w,1,w*B+L,z*A+M]
from itertools import permutations
det=sum((-1)**sum(p[i]>p[j] for i,j in pairs)*prod(J[i][p[i]] for i in I) for p in permutations(I))
assert not det-A*B
equal(mm(tr(J),S,J),mat(4,lambda i,j:g[i][j]-Q*g[i][j].part(7)))
print('neutral metric pullback, Jacobian',det)
