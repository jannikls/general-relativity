"""Binary spinor polynomials with the derivative index recovered by polarization."""
import sympy as s
from math import comb
from itertools import product
m,c,z=s.symbols('m c z')
f,g=1+z*z,1+m*z*z
p=s.expand(f*g)
coeff=lambda F,n,i: F.expand().coeff(z,i)/s.Integer(comb(n,i))
def split(F,n,b):
 return (s.diff(F,z) if b else n*F-z*s.diff(F,z))/n
def jets(tag):
 r,t,x,y,i,j=s.symbols(' '.join(h+tag for h in 'rtxyij'))
 Y=[r+5*i,j,x+(m+1)*(r+6*i)/12,y+(m+1)*(t+6*j)/12,m*i,m*(t+5*j)]
 goal=sum(comb(5,d)*q*z**d for d,q in enumerate(Y))
 w=s.symbols(tag+'0:10')
 X,B=[sum(W[d]*z**d for d in range(4)) for W in (w[:4],w[4:8])]
 eq=[s.expand(split(X,3,b)*g+f*split(B,3,b)+w[8+b]*p-split(goal,5,b)).coeff(z,d)
     for b in range(2) for d in range(5)]
 M,b=s.linear_eq_to_matrix(eq,w)
 sol=(M.inv()*b).applyfunc(s.factor)
 assert sol[8]==-i and sol[9]==-j
 print('Bianchi det, cubic coordinates',s.factor(M.det()),list(sol))
 return [(split(X,3,d).subs(dict(zip(w,sol))),split(B,3,d).subs(dict(zip(w,sol))),sol[8+d]) for d in (0,1)],(r,t,x,y)
def anti(F,n):
 # solve overdetermined tensor system using curvature as a vector field on binary forms
 hs=s.symbols('h:'+str(2*(n+2)))
 h=lambda a,d:hs[a*(n+2)+d]
 eq=[]
 for a,b in product(range(2),repeat=2):
    l,r,t=[coeff(p,4,j+a+b) for j in range(3)]
    action=(-r-z*t)*(n*F-z*F.diff(z))+(l+z*r)*F.diff(z)
    for j in range(n+1):
        eq.append(h(a,b+j)+h(b,a+j)-2*c*coeff(action,n,j))
 M,B=s.linear_eq_to_matrix(eq,hs)
 assert M.rank()==M.row_join(B).rank()==len(hs)
 sol=s.linsolve((M,B),hs)
 return sum(comb(n,d)*z**d*list(sol)[0][d+1] for d in range(n+1))
def bilinear(A,B):
 X,Y,U=A
 L,N,V=B
 return X*N+Y*L+U*(L*g+f*N)+V*(X*g+f*Y)
A,(r,t,x,y)=jets('a')
B,(R,T,X,Y)=jets('b')
Z=anti(f,2)*g+f*anti(g,2)-anti(p,4)+bilinear(A[0],B[1])-bilinear(B[0],A[1])
Z=Z-Z.subs(z,0)*p
W=[s.factor(coeff(Z,4,d)) for d in [1,3,4,2]]
print('trace-free tests',W)
assert all(s.cancel(fo-tar)==0 for fo,tar in zip(W,[-2*m*(r*X-R*x)/(m-1)**2,2*m*(t*Y-T*y)/(m-1)**2,-2*m*(m+1)*(r*Y-R*y+t*X-T*x)/(m-1)**2]))
S,D=s.symbols('S D')
last=W[-1]*216*(m-1)**2
ep=dict(zip([r,t,R,T,x,y,X,Y],[S*r,S*t,S*R,S*T,D*r,D*t,D*R,D*T]))
N=(m+1)*(m*m+14*m+1)*S**2-48*(m*m-10*m+1)*S*D-720*(m+1)*D**2
assert not s.cancel(last.xreplace(ep)+(r*T-t*R)*N-18*c*(m-1)**4)
assert not s.cancel(last.subs({m:-1,x:0,y:0,X:0,Y:0})-288*c)
h=(1+m)/6
I,J=c**2*(m+3*h*h),c**3*(m*h-h**3)
print('IJ determinant',s.factor(s.Matrix([I,J]).jacobian([c,m]).det()))
print('discriminant',s.factor(I**3-27*J**2))
# homogeneous NP slot derivatives, plus signs on covariant components
r,t,T,R,k,sg,K,Sg=s.symbols('rho tau tauP rhoP kap sig kapP sigP')
offs=[(-k,-T),(-sg,-R),(-r,-Sg),(-t,-K)]
# Off-diagonal entries are minus dyad derivatives. In NP: Do=-k iota, D iota=-tau' o.
# choose positive entries, derive curl by symmetry, and check its sign directly.
for n in (2,4):
 phi=s.symbols('p:'+str(n+1))
 def con(i,d):
    l,b=offs[i]
    return -((n-d)*l*phi[d+1] if d<n else 0)-(d*b*phi[d-1] if d else 0)
 for i,d in product(range(2),range(n)):
    print('n',n,'(op',i,',slot',d+1,') - (op',i+2,',slot',d,') =',con(i+2,d)-con(i,d+1))
