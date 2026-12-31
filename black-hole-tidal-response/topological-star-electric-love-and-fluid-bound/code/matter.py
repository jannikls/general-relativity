"""Static axisymmetric quadrupole. Mixed Einstein tensor, anisotropic closure and uniform DEC margins."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
import sympy as s
import itertools
t,r,c,phi,C=s.symbols('t r c phi C',positive=True)
A,F,H,K=[s.Function(j)(r) for j in ('A','F','H','K')]
J=1-c**2
Y=s.legendre(2,c)
g=[-A,1/F,r*r/J,r*r*J]
h=[-H*Y,H*Y,K*Y,K*Y]
z=[t,r,c,phi]
Z=range(4)
def d(expr,i):return s.diff(expr,z[i])
def christ(a,k,i,j):
    return ((d(a[k],j) if k==i else 0)+(d(a[k],i) if j==k else 0)-(d(a[i],k) if i==j else 0))/(2*g[k])
def can(v):return s.factor(s.cancel(s.together(v)))
G={}
U={}
for k,i,j in itertools.product(Z,repeat=3):
    G[k,i,j]=christ(g,k,i,j)
    U[k,i,j]=can(christ([a*b for a,b in zip(g,h)],k,i,j)-h[k]*G[k,i,j])
def dd(a,i,j):return sum(d(a[k,i,j],k)-d(a[k,i,k],j) for k in Z)
def quad(a,b,i,j):return sum(a[k,k,l]*b[l,i,j]-a[k,i,l]*b[l,k,j] for k in Z for l in Z)
def tensor(b):
    B=s.Matrix(4,4,lambda i,j:can(b(i,j)))
    return (B-s.eye(4)*s.trace(B)/2).applyfunc(can)
def ric(i,j):return (dd(G,i,j)+quad(G,G,i,j))/g[i]
B=tensor(ric)
T=tensor(lambda i,j:(dd(U,i,j)+quad(U,G,i,j)+quad(G,U,i,j))/g[i]-h[i]*ric(i,j))
for i,j in itertools.product(Z,repeat=2):
    if i!=j and {i,j}!={1,2}:assert T[i,j]==0 and B[i,j]==0
assert can(T[2,2]-T[3,3])==0
print("offdiag",can(T[1,2]/s.diff(Y,c)))
subK={K.diff(r):H.diff(r)+A.diff(r)/A*H}
assert all(can(T[i,j].subs(subK))==0 for i,j in [(1,2),(2,1)])
print("radial pressure",can((T[1,1]/Y).subs(subK)))
def values(a,f,p,q):
    dic={A:a,F:f,H:p,K:q}
    def val(v):return can(v.subs(dic).doit())
    for i,j in itertools.product(Z,repeat=2):
        if i!=j:
            assert val(B[i,j])==0 and val(T[i,j])==0
    return [val(B[i,i]) for i in Z],[val(T[i,i]/Y) for i in Z]
out=r*(r-2*C)
ko=r*r-2*C*C
assert values(1-2*C/r,1-2*C/r,out,ko)==([0]*4,[0]*4)
print("Schwarzschild exterior: vacuum background + growing mode, all mixed components OK")
f=1-2*C*r*r
b=-3*C/(1-2*C)
e=18-24*C-2*b
p=r*r*f*(1+b*(1-r*r)+e*(1-r*r)**2)
q=p+s.integrate(s.cancel(2*C*r*p/f),(r,0,r))
for m,n in [(p,out),(q,ko)]:
    for j in [0,1]:assert can((m-n).diff(r,j).subs(r,1))==0
print("four surface data H,H',K,K' OK")
bg,t1=values((1-2*C)**s.Rational(3,2)/s.sqrt(f),f,p,q)
print("8pi T_0",bg)
assert all(can(m-n)==0 for m,n in zip(bg,[-6*C,0,3*C**2*r**2/f,3*C**2*r**2/f]))
assert t1[1].subs(r,1).simplify()==0
for i in [0,1,2]:
    print('8pi dT/Y',i,t1[i])
    assert can(t1[i].subs(r,0))==0
    v=can(t1[i].subs(C,s.Rational(1,10)))
    u,d0=s.fraction(v)
    # bound the denominator by Bernstein or triangle
    def norm(a):return sum(abs(k) for k in s.Poly(a,r).all_coeffs())
    low=abs(d0.subs(r,0))-norm(d0-d0.subs(r,0))
    assert low>0
    print('C=.1 sup <=',norm(u)/low)
    assert norm(u)<2000*low
assert can((t1[1]-t1[2]).diff(r,2).subs(r,0))==0
assert can(s.limit(t1[1]/p,r,0)-3*C)==0
print('central and surface checks PASS')

