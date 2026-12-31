"""Orthogonal frame brackets, Pfaffian contraction and explicit root differentiation."""
from sympy import *
from itertools import product,combinations
from functools import lru_cache
def ok(x):assert cancel(x)==0,x
# rational uniformizing parameter for the physical sheet
t,q,s=symbols('tanHalfP tanQ s')
p=2*t/(1-t*t); c=(1+t*t)/(1-t*t)
P=lambda f:diff(f,t)*(1+t*t)/2
Q=lambda f:diff(f,q)*(1+q*q)
D=[P,Q,lambda f:0,lambda f:0]
# lengths relative to A from the metric
lengths=[(1-p*0)*(1/c)**Rational(3,4)*(1+q*q)**Rational(1,8)]*2+[(1/c/sqrt(1+q*q))**Rational(1,2)*((1+t)/(1-t))**sign for sign in [1,-1]]
r=range(4)
g=[-1,1,1,1]
L=Matrix(4,4,lambda i,j:cancel(D[i](lengths[j])/lengths[j]))
# bracket C scaled by e^A
def C(i,j,k):return L[j,i]*int(k==i)-L[i,j]*int(k==j)
@lru_cache(None)
def G(i,j,k):return cancel((C(i,j,k)-g[k]*g[i]*C(j,k,i)+g[k]*g[j]*C(k,i,j))/2)
@lru_cache(None)
def R(a,b,i,j):
    if i==j or a==b:return 0
    def d(i,j):return D[i](G(j,b,a))-L[i,0]*G(j,b,a)+sum(G(j,b,k)*G(i,k,a) for k in r)
    return cancel(g[a]*(d(i,j)-d(j,i)-sum(C(i,j,k)*G(k,b,a) for k in r)))
for b,j in product(r,repeat=2):ok(sum(g[i]*R(i,b,i,j) for i in r))
l,n,m,h=[Matrix(v)/sqrt(2) for v in [(1,1,0,0),(1,-1,0,0),(0,0,1,I),(0,0,1,-I)]]
a=diag(*g)*(l+s*h);d=diag(*g)*(m+s*n)
W=Poly(sum(R(i,j,k,w)*a[i]*d[j]*a[k]*d[w] for i,j,k,w in product(r,repeat=4)),s)
ok(W.as_expr()-3*(-c*(p+q)+(3*p**2+q**2+4)*s**2-c*(p-q)*s**4)/4)
U,V=[cancel(W.nth(i)/W.nth(0)) for i in [2,4]]
print('vacuum Ricci, quartic from frame, U=',factor(U),'V=',factor(V))
def wedge(u,v):return u*v.T-v*u.T
def val(y,pt):return factor(radsimp(simplify(sympify(y).subs(pt))))
def defect(b,e,i,j,pt):
    F=-wedge(n,h)+b*(wedge(m,h)-wedge(l,n))/2+e*wedge(l,m)
    # reduced coordinate log gradient rho_i=e^(A-L_i) omega_i
    def rhs(i):
        return sum(LeviCivita(a,i,k,j)*(D[a](F[k,j])+(L[a,k]+L[a,j])*F[k,j]) for a in range(2) for k,j in combinations(r,2) if len(set((a,i,k,j)))==4)
    rh=Matrix([rhs(i) for i in r])
    # determine Pfaffian sign from our oriented coframe
    pf=F[0,1]*F[2,3]-F[0,2]*F[1,3]+F[0,3]*F[1,2]
    A=-F*rh/pf
    def der(i,j):return D[i](A[j])+(L[i,j]-L[i,0])*A[j]
    return val(der(i,j)-der(j,i),pt)
for pt in [{t:Rational(1,3),q:Rational(5,12)},{t:Rational(1,4),q:Rational(-1,5)}]:
    print('point',pt,'p, U, V',*[val(y,pt) for y in [p,U,V]])
    for sign in [1,-1]:
        ev=(U+sign*sqrt(U**2-4*V))/2
        e=sign*sqrt(V)
        for b,w,j in [(0,ev,1),(sqrt(2*e-U),e,2),(-sqrt(2*e-U),e,2)]:
            v=defect(b,w,0,j,pt)
            assert v.is_zero==False
            print('0'+str(j),v,N(v,20))
            if pt[t]==Rational(1,3):
                if j==1:target=-sign*9194834113*sqrt(41371)/1971716706432
                else:
                    target=-sign*(888828905000092469*sqrt(15)+sign*277814375483014217*sqrt(210))/(257637649640448*(211+sign*15*sqrt(14))**Rational(3,2))
                    if val(b,pt)<0:target=-target
                ok(simplify(v-target))
print('PASS')
