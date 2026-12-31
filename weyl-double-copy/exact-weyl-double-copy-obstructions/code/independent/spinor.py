"""Generate the GL2 action on homogeneous forms and lift the vacuum Riemann tensor."""
from sympy import *
from itertools import product,combinations
def ok(v):assert expand(v)==0, v
for roots,expected in zip(['abcd','aabc','aaab','aabb','aaaa'],[3,2,1,2,1]):
    pairs=set()
    for c in combinations(range(4),2):
        pairs.add(tuple(sorted(''.join(roots[i] for i in range(4) if (i in c)==j) for j in [True,False])))
    assert len(pairs)==expected
    print(roots,sorted(pairs))
x,y=symbols('x y')
a,b,c,d,e,f,U,V=symbols('a b c d e f U V')
def equations(n,k):
    H=binomial(n,k)*x**(n-k)*y**k
    def nab(a,b,c,u):
        return u*H-(a*x+c*y)*diff(H,x)-(b*x-a*y)*diff(H,y)
    div=Poly(diff(nab(a,b,c,U),y)-diff(nab(d,e,f,V),x),x,y)
    return solve(div.coeffs(),[b,f,U,V],dict=True)
for n,k in [(4,3),(2,1),(4,2),(4,4),(2,2)]:
    sol=equations(n,k)[0]
    print('valence, index',n,k,sol)
    if k==3:assert sol=={b:0,U:-2*a-2*e,V:-2*d-4*c}
    if k==1:assert sol=={U:-2*e,V:-2*c}
# g = -epsilon tensor epsilon; project curvature to traceless unprimed connection.
ep=Matrix([[0,1],[-1,0]])
g=-kronecker_product(ep,ep)
P=symbols('Psi0:5');Q=symbols('barPsi0:5')
def R(a,b,c,d):
    A,B,C,D=[divmod(i,2) for i in [a,b,c,d]]
    return P[A[0]+B[0]+C[0]+D[0]]*ep[A[1],B[1]]*ep[C[1],D[1]]+Q[A[1]+B[1]+C[1]+D[1]]*ep[A[0],B[0]]*ep[C[0],D[0]]
for i,j in product(range(4),repeat=2):
    ok(sum(g[a,b]*R(a,i,b,j) for a,b in product(range(4),repeat=2)))
def unprimed(i,j):
    E=g*Matrix(4,4,lambda a,b:R(a,b,i,j))
    return Matrix(2,2,lambda a,b:sum(E[2*a+k,2*b+k] for k in (0,1))/2)
print('R(Y0,Y1)',unprimed(2,3),'R(X0,X1)',unprimed(0,1))
ok(unprimed(2,3)[0,0]-P[3]);ok(unprimed(0,1)[1,0]+P[0])
# Validate normalization by contracting against (o+t iota) x (o',iota').
ok(sum(R(i,j,k,l)*x**((i+j+k+l-2)//2) for i,k in product([0,2],repeat=2) for j,l in product([1,3],repeat=2))-sum(binomial(4,i)*P[i]*x**i for i in range(5)))
A,B,C=[symbols(s+'0:4') for s in 'ABC']
def conn(i):
    p,q,r=symbols('primeda primedb primedc')
    return kronecker_product(Matrix([[A[i],C[i]],[B[i],-A[i]]]),eye(2))+kronecker_product(eye(2),Matrix([[p,q],[r,-p]]))
br=conn(2)[:,3]-conn(3)[:,2]
eta=Matrix([2*B[2],2*B[3],0,0])
da,W=symbols('da W')
val=solve(Eq(2*da-2*W,-eta.dot(br)),W)[0]
expected=da+(conn(2)*conn(3)-conn(3)*conn(2))[0,0]
ok(val-expected)
print('bracket projection',br[:2],'curl',val,'= Psi3, independent of primed connection and twist')
rho=symbols('rho')
for name,bad in [('drop X components',da),('reverse bracket',2*da-val),('omit curvature product',val-C[2]*B[3])]:
    residual=expand((bad-expected).subs(B[2],-rho))
    assert residual.subs(rho,1+I).subs({B[3]:1,C[2]:2,C[3]:1})!=0
    print('REJECTED',name,residual)
print('PASS')
