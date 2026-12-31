"""Independent symbolic tests in Q(i), polynomial jets and free words."""
if not __debug__:
    raise SystemExit("disabled assertions: remove -O, -OO or PYTHONOPTIMIZE")
from sympy import (symbols, Matrix, diag, I, eye, zeros, diff, cancel, expand, simplify,
                   Rational as Q, Poly, Function, sqrt, factor, solve, together)
from itertools import product,combinations_with_replacement
def van(e):
    if isinstance(e,Matrix): return all(van(x) for x in e)
    return cancel(expand(e))==0
x,k,z,w,f,h,a,c,da,dc,r,t=symbols('x k z w f h a c da dc r t')
s1=Matrix([[0,1],[1,0]]); s2=Matrix([[0,-I],[I,0]]); s3=diag(1,-1)
def comm(A,B): return A*B-B*A
def star(M,pairs=()):
    return M.applyfunc(lambda q:q.xreplace({I:-I,**dict(pairs)})).T
def U(z,w): return diag(z/w,w/z)
def T(z,w,p,q,F): return U(z+p,w+q)*F*U(w,z)
for i,S in enumerate((s3,s2)):
    F=s1-x*x*S
    A=T(z,w,a,c,F)
    assert van(T(z+a,w+c,-a,-c,F)-star(A,[(z,w),(w,z),(a,c),(c,a)]))
    R=diag(r**2,r**-2)
    assert van(T(z*r,w/r,a*r,c/r,F)-R*A*R.inv())
    assert van(s1*star(F).T*s1-F)==bool(i)
    assert not van(A-T(z+da,w+dc,a,c,F))
    assert van(T(z+da,w+dc,a,c,F)*T(z,w,da,dc,F.subs(x,-x))-T(z+a,w+c,da,dc,F.subs(x,-x))*A)
    # Exact Fourier constant term, g=(sin x + sin 2x/2).
    G={j:1/(2*I*j) for j in (1,2,-1,-2)}
    B={j:G[j]*(s1-j*j*S) for j in G}
    second=sum((comm(B[-j],I*j*B[j]) for j in G),zeros(2))
    third=sum((comm(B[l],comm(B[j],I*m*B[m])) for l,j,m in product(G,repeat=3) if l+j+m==0),zeros(2))
    assert van(second) and van(2*third/3-3*(s1+S))
    print('Pauli',3-i,'reality',bool(i),'second',second.tolist(),'cubic / pi',(2*third/3).applyfunc(expand).tolist())
# Free words, independent of the Pauli realization.
X,Y,Z=symbols('X Y Z',commutative=False)
Zp=-comm(X,Y)/2
assert expand((comm(X,Zp)+comm(Z,Y))/2+comm(X,comm(X,Y))/6-
              (comm(Zp,X)+comm(Z,Y))/2+comm(X,comm(X,Y))/3)==0
print('BCH -1/3 exact after derivative subtraction')
# Polynomial and rational jets. Verify primitives directly rather than use Euler sufficiency.
g,m=[Function(n)(x) for n in ('g','m')]
D=lambda f:diff(f,x)
h=D(m)/D(g); A=g*D(h)-h*D(g)
assert van(A-D(g*h-2*m))
assert van(g*A/2-3*D(g)*m/2-D((g*g*h-3*g*m)/2))
assert van(h*A/2+3*D(m)**2/(4*D(g))-D(g*h*h/4))
def E(F,u):
    return cancel(sum((-1)**i*diff(diff(F,diff(u,x,i)),x,i) for i in range(5)))
assert not van(E(h*A/2,m)) and together(E(h*A/2,m)).as_numer_denom()[1].has(D(g))
assert van(E(D(g)/g,g)) # rational Euler test alone misses log primitives
assert all(not van(E(diff(g,x,2)**2*diff(m,x,2),u)) for u in (g,m))
print('two primitives, cubic pole detected by E_m =',E(h*A/2,m))
assert Q(2*2*3,1)!=Q(2*1*1,2)+Q(2*1*2,-1) # m=v² at (v,vprime,gprime)=(1,1,2),(1,2,-1)
assert van(E(g*diff(g,x,3)-D(g)*diff(g,x,2),g))
p=Matrix(symbols('p:3')); q=Matrix(symbols('q:3'))
u=p.cross(q); v=p.cross(u)
assert van(v.dot(v)-p.dot(p)*u.dot(u))
N=Matrix([[0,1],[0,0]])
assert van(comm(N,comm(N,s3))) and not van(comm(N,s3))
print('cross-product identity and nilpotent failure passed')
# Bending tests (first variation of the flat dispersion, then action on a transverse test function).
y,b,d,e,s,j=symbols('y b d e s j')
om=sqrt(k**2*(1+t*b)**2+(e+t*k*d)**2+(s+t*k*j)**2)
assert van(diff(om,t).subs(t,0)*om.subs(t,0)-k*k*b-k*(e*d+s*j))
psi=Function('psi')(y); f=Function('f')(x,y); xi=Function('xi')(x,y)
for r0 in range(3):
    K=expand(f*(D(xi)*diff(psi,y,r0)-diff(D(xi)*psi,y,r0)))
    assert all(van(D(K.coeff(diff(D(xi),y,l)))) for l in range(3))==(r0==0)
print('bending force k^2 times xi_x plus k eta.grad xi before division; operator obstructions 0,1,1')
# Angular functional relation and scalar shift commutators.
eta=Matrix([Q(3,7),Q(5,3)]); v1=Matrix([3,4]); v2=Matrix([0,5])
for fun in (lambda q,n:q.dot(n)/n.dot(n),lambda q,n:Matrix.hstack(q,n).det()/n.dot(n),lambda q,n:1):
    print('scalar commutator',fun(v1,eta+v2)*fun(v2,eta)-fun(v2,eta+v1)*fun(v1,eta))
l1,l2,alpha,beta=symbols('l1 l2 alpha beta')
S1=Function('S1')(alpha,beta)*Function('A')(y)
S2=Function('S2')(alpha,beta)*Function('B')(y)
pb=lambda p,q:diff(p,alpha)*diff(q,y)-diff(p,y)*diff(q,alpha)
assert van(pb(S1,I*l2*S2)+pb(S2,I*l1*S1)-I*(l2-l1)*pb(S1,S2))
# Toy metric, its inverse frame, and the restricted evolution obstruction.
R=a*c; P=a*a/c; Qb=c*c/a
W=Matrix([[-P*k,1-R*k*k],[1,Qb*k]])
Wc=star(W,[(a,c),(c,a)])
H=Matrix([[1+R*k*k,c**3*k**3],[a**3*k**3,1-R*k*k+R**2*k**4]])
assert van(H-Wc*W) and van(H.det()-1) and van(W.det()+1)
assert van(W.subs({a:t*z,c:t/z},simultaneous=True)-Matrix([[-t*z**3*k,1-t*t*k*k],[1,t*k/z**3]]))
A,B=symbols('A B')
vec=Matrix([-Qb*A*k+c*B*(1-R*k*k)/a**2,A+B*k])
assert van(W*vec-Matrix([A,c*B/a**2]))
print('toy norm Wv = (A,cB/a²), det W=-1, det H=1')
u1,u2,v1,v2=symbols('u1 u2 v1 v2')
drv=lambda v:diff(v,a)*da+diff(v,c)*dc
G=k*Matrix([[0,I*drv(P)+v1*da+v2*dc],[-I*drv(Qb)+u1*da+u2*dc,0]])
X=I*Wc*W.applyfunc(drv)+Wc*G*W
e=expand(X[0,1]); assert van(e.coeff(k,1)-u1*da-u2*dc)
res=Poly(cancel(a*a*e.coeff(k,3)),a,c,da,dc)
bad=[v for idx,v in res.terms() if idx[0]<2]
assert not solve(bad,[u1,u2,v1,v2],dict=True)
print('restricted G cubic pole conditions',bad)
L,M,N,O,l,m,n,o=symbols('L M N O l m n o')
# Arbitrary X_0, X_1. Higher coefficients are forced by degree G <= 1.
X01=Matrix([[L,M],[N,O]])+k*Matrix([[l,m],[n,o]])
GG=star(W.inv(),[(a,c),(c,a)])*X01*W.inv()-I*W.applyfunc(drv)*W.inv()
low=GG.applyfunc(lambda p:expand(p).coeff(k,0)+k*expand(p).coeff(k,1))
Y=I*Wc*W.applyfunc(drv)+Wc*low*W
obstruction=cancel(a*a*expand(Y[0,1]).coeff(k,3))
assert expand(obstruction).coeff(a,1).coeff(c,3)==-2*I*da
assert all(i>=2 or j>=4 or (i,j)==(1,3) for (i,j),val in Poly(obstruction,a,c).terms())
print('general differential X, a^2 [k^3] X12 =',obstruction)
assert [v for v in combinations_with_replacement(range(2,9,2),3) if sum(v)==8]==[(2,2,4)]
print('even positive partition of 8 into three orders is 2+2+4')
