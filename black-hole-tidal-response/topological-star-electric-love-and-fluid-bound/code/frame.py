"""Compute the target connection, tidal operator, base Ricci tensor and cap constraints."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
import sympy as S
from itertools import product
from functools import lru_cache
def check(v):
    assert S.cancel(S.together(v))==0,S.factor(v)
x,c,X,L=S.symbols("x c X L",positive=True)
J=1-c*c
D=x*x-1
H=X*X-1
r=x+X
def geometry(coords,g):
    I=g.inv()
    R=range(len(coords))
    @lru_cache(None)
    def G(i,j,k):
        return S.factor(sum(I[i,a]*(g[j,a].diff(coords[k])+g[a,k].diff(coords[j])-g[j,k].diff(coords[a]))/2 for a in R))
    @lru_cache(None)
    def riem(i,j,k,l):
        return S.factor(G(i,l,j).diff(coords[k])-G(i,k,j).diff(coords[l])+sum(G(i,k,a)*G(a,l,j)-G(i,l,a)*G(a,k,j) for a in R))
    return G,riem
d,z,p=S.symbols("d z p")
metric=S.diag(1,3,-3*H*S.exp(-2*z))/2
G,R=geometry([d,z,p],metric)
I=range(3)
for i,j,k,l in product(I,repeat=4):
    expect=0 if 0 in [i,j,k,l] else -S.Rational(2,3)*(int(i==k)*metric[j,l]-int(i==l)*metric[j,k])
    check(R(i,j,k,l)-expect)
print("target curvature 81 entries OK")
E=S.sqrt(D)/r
T=-(X*x+1)/r
frame=S.Matrix([[1,-3,0],[T,T,H*E],[E**2,E**2,T*E]])
def val(f):return f.subs(z,S.log(E))
for a,i in product(I,repeat=2):
    check(-D*frame[i,a].diff(x)+sum(val(G(i,j,k))*frame[j,0]*frame[k,a] for j,k in product(I,repeat=2)))
    check(sum(val(R(i,j,k,l))*frame[j,0]*frame[k,a]*frame[l,0] for j,k,l in product(I,repeat=3))+(frame[i,a] if a==2 else 0))
for v in frame.T*val(metric)*frame-S.diag(2,6,-3*H/2):check(v)
print("parallel frame, Gram matrix and Jacobi operator OK")
# Exact differentiation of the base metric at first order.
e,phi=S.symbols('epsilon phi')
K=S.Function("K")(x)
Y=S.Function("Y")(c)
for lapse in [False,True]:
    A=1+2*e*S.Function('B')(x)*Y if lapse else 1
    C=D*(1+2*e*K*Y)
    G,R=geometry([x,c,phi],S.diag(A,C/J,C*J))
    def ric(i,j):
        return sum(R(a,i,a,j) for a in I)
    def pert(u):return u.diff(e).subs(e,0)
    if lapse:
        check(pert(ric(1,1)*J-ric(2,2)/J)+S.Function('B')(x)*J*Y.diff(c,2))
        print("tracefree angular equation forces zero lapse for ell>=2")
        continue
    for i,j in product(I,repeat=2):
        check(ric(i,j).subs(e,0)-(2/D**2 if i==j==0 else 0))
    check(pert(ric(0,1))+K.diff(x)*Y.diff(c))
    check(pert(ric(0,0))+2*(K.diff(x,2)+2*x*K.diff(x)/D)*Y)
    check(pert(ric(1,1)*J).subs(Y.diff(c,2),(2*c*Y.diff(c)-L*Y)/J)-
        ((L-2)*K-D*K.diff(x,2)-4*x*K.diff(x))*Y)
    print("base background + radial, angular and mixed constraints OK")

