"""Generate divergence equations by differentiating each dyad slot."""
from geometry import *
from itertools import product
from collections import Counter
def allocation(word):
    L=Counter(word)
    return {tuple(sorted((''.join(sorted((a,b))),''.join(sorted((Counter(word)-Counter((a,b))).elements()))))) for a,b in product(L,repeat=2) if Counter((a,b))<=L}
for word,n in [('aaab',1),('aabc',2),('abcd',3),('aabb',2),('aaaa',1)]:
    A=allocation(word)
    assert len(A)==n
    print(word,sorted(A))
ax,bx,cx,ay,by,cy=s.symbols('ax bx cx ay by cy')
U,V=s.symbols('Xlog Ylog')
def divergence(n,i):
    # For one nonzero normalized component with i iota slots
    def cov(x,j):
        a,b,c,z=(ax,bx,cx,U) if x else (ay,by,cy,V)
        r=z if j==i else 0
        for slot in range(n):
            if slot<j:r-=c*int(i==j-1)-a*int(i==j)
            else:r-=a*int(i==j)+b*int(i==j+1)
        return r
    return [s.expand(cov(True,j+1)-cov(False,j)) for j in range(n)]
for n,i in [(4,3),(2,1),(4,2),(4,4),(2,2)]:
    R=divergence(n,i)
    print(n,i,R)
    sol=s.solve(R,[bx,U,V],dict=True)
    if n==4 and i==3:
        assert sol==[{bx:0,U:-2*ax-2*by,V:-2*ay-4*cx}]
    if n==2 and i==1:assert sol==[{U:-2*by,V:-2*cx}]
# Exterior derivative of dlog(Psi3)-2 omega+2a.
c0,c1,b0,b1,A,P=s.symbols('c0 c1 b0 b1 da Psi3')
spin_curvature=A+c0*b1-c1*b0
bracket=2*(c0*b1-c1*b0)
check((2*A+bracket)/2-spin_curvature)
print('d omega =',spin_curvature,'= Psi3; dropping X correction would give',A)
# NP identity independently in component coordinates, with arbitrary conjugate symbols
al,be,ga,ep,pi,mu,rho,tau,la,nu,bb,tb,mb,gb=s.symbols('al be ga ep pi mu rho tau la nu bb tb mb gb')
DAl_dbGa=(rho+ep)*nu-(tau+be)*la+(gb-mb)*al+(bb-tb)*ga-P
comm=lambda d,m,h,u:-nu*d+la*m+(mb-gb+ga)*h+(tb-al-bb)*u
da=-DAl_dbGa-comm(ep,be,al,ga)
check(da+nu*rho-la*tau-P)
print('NP Ricci reduction OK')
# Kundt type III with explicit polynomial H0 and Schwarzschild, plane-wave controls
u,v,z,b=s.symbols('u v z b')
X=[u,v,z,b]
def test(H,W,Wb):
    E=s.Matrix([[1,0,0,0],[H,1,W,Wb],[0,0,1,0],[0,0,0,1]])
    ric,C=frame(X,E)
    assert ric==s.zeros(4)
    return E,C
E,C=test(v*(z+b)+z*b**3+b*z**3,b*b,z*z)
f,g,h=forms(E)
O=multiplier(X,g+C[4]/C[3]*h)
dd=defect(X,O)
print('Kundt III',C,dd)
assert dd==[0,-1,0,0,0,0]
a=s.Function('a')(u); ac=s.Function('ac')(u)
E,C=test(a*z*z+ac*b*b,0,0)
assert C==[0,0,0,0,2*a] and exterior(X,forms(E)[2])==s.zeros(4,1)
print('N',C,'closed null field')
r,M=s.symbols('r M')
X=[r,u,z,b]; P0=(1+z*b)/s.sqrt(2)
E=s.Matrix([[0,1,0,0],[1,s.Rational(1,2)-M/r,0,0],[0,0,r/P0,0],[0,0,0,r/P0]])
ric,C=frame(X,E)
assert ric==s.zeros(4) and C==[0,0,-6*M/r**3,0,0]
assert exterior(X,forms(E)[1]/r**2).applyfunc(red)==s.zeros(4,1)
check(s.diff((r*r-2*M*r)*s.diff(1/r,r),r)/r**2+2*M/r**4)
print('D',C,'closed middle field; box(1/r)=-2M/r^4')
# NK local transverse proof, ∂z x = ∂b x = 1/2.
x=s.symbols('x',positive=True)
h,hz,beta=s.symbols('h hz beta')
w=h-2*beta/s.sqrt(x); sig=-x**s.Rational(3,2)*w*w/2
Q=3*sig/(2*x)-s.diff(sig,x)
check(Q-beta*w)
R=8*x*x*(s.diff(Q,x)/2+hz*s.diff(Q,h))/3+2*x*Q-sig
check(R-(8*beta*hz*x*x/3+h*h*x**s.Rational(3,2)/2-2*beta**2*s.sqrt(x)/3))
print('NK aligned',s.expand(R))
y,q,yp,qp=s.symbols('y q yp qp')
J=1+4*x*y/3
Q=q*s.sqrt(J)/x**2
dz=lambda f:s.diff(f,x)/2
db=lambda f:dz(f)+yp*s.diff(f,y)+qp*s.diff(f,q)
check((3/(4*x)+y)*(8*x*x*dz(Q)/3+2*x*Q)+Q/2)
B=red(x**3*J**s.Rational(3,2)*(4*x*dz(db(Q))+3*db(Q)+dz(Q)))
print('NK crossed polynomial',B)
check(B.subs(x,0)-2*q)
# Kasner rational family plus direct Maxwell system
k,t,a,b,c,Q=s.symbols('k t a b c Q')
y,z=s.symbols('fy fz')
div=y+k*z; curl=k*y-z
check(div+k*curl-(1+k*k)*y);check(k*div-curl-(1+k*k)*z)
T=1+t+t*t
p=[-t/T,(1+t)/T,t*(1+t)/T]
check(sum(p)-1);check(sum(x*x for x in p)-1)
for i in range(3):
    a,b,c=p[i],p[(i+1)%3],p[(i+2)%3]
    A=red(b*(1-b)-a*(1-a));B=red(c*(1-c)-a*(1-a))
    check(A-(b-a)*c);check(B-(c-a)*b)
    k2=-B/A; Q=red((k2*(a+b)+a+c)/(1+k2))
    gap=red(a+b-Q)
    print('Kasner',i,'A',A,'B',B,'gap',gap)
    for u0 in [s.Rational(i,7) for i in range(-130,131)]:
        if all(x.subs(t,u0)!=0 for x in [A,B,A-B]):
            assert (gap*(a-1)).subs(t,u0)!=0
print('PASS')
