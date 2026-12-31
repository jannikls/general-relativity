"""Coordinate derivation in t, z=cos(theta), phi. Requires SymPy."""
import sympy as s
t,z,p=s.symbols('t z p',real=True)
x=t,z,p
def F(n):return s.Function(n)(*x)
a,u,P,Q,A,B,v=[F(l) for l in ['alpha','U','p_z','p_phi','A','B','v']]
h=1-z*z
g=s.diag(a*a,1/h,h)
gi=s.diag(1/a**2,h,1/h)
G=range(3)
def ck(name,expr):
    y=s.factor(s.together(expr))
    if y!=0: raise ValueError(name,y)
    print('PASS',name)
def C(i,j,k):
    return gi[i,i]*(g[i,j].diff(x[k])+g[i,k].diff(x[j])-g[j,k].diff(x[i]))/2
def ric(j,k):
    return sum(C(i,j,k).diff(x[i])-C(i,j,i).diff(x[k])+
               sum(C(i,i,l)*C(l,j,k)-C(i,k,l)*C(l,j,i) for l in G) for i in G)
R=sum(gi[i,i]*ric(i,i) for i in G)
lap=lambda y:(h*y.diff(z)).diff(z)+y.diff(p,p)/h
ck('scalar',R-2+2*lap(a)/a)
D=lambda y:sum(gi[i,i]*(y.diff(x[i],2)-sum(C(k,i,i)*y.diff(x[k]) for k in G)) for i in G)
ck('laplace',D(v)-v.diff(t,2)/a**2+a.diff(t)*v.diff(t)/a**3-lap(v)-
   (h*a.diff(z)*v.diff(z)+a.diff(p)*v.diff(p)/h)/a)
K=s.Matrix([[a*a*u,a*P,a*Q],[a*P,(A/a-u/2)/h,B/a],[a*Q,B/a,h*(-A/a-u/2)]])
L=gi*K
ck('trace',s.trace(L))
ck('norm',s.trace(L*L)-3*u*u/2-2*(h*P*P+Q*Q/h)-2*(A*A+B*B)/a**2)
def div(j):
    return sum(L[i,j].diff(x[i])+sum(C(i,i,k)*L[k,j]-C(k,i,j)*L[i,k] for k in G) for i in G)
ck('momentum_t',a*div(0)-a*u.diff(t)-(h*a*a*P).diff(z)-(a*a*Q).diff(p)/h)
for j,Dp,dT in [(1,P,A.diff(z)+B.diff(p)/h+h.diff(z)*A/h),
                (2,Q,(h*B).diff(z)-A.diff(p))]:
    ck('momentum_'+str(j),a*div(j)-Dp.diff(t)-dT+(a*u).diff(x[j])/2+u*a.diff(x[j]))
e=s.Symbol('epsilon')
f=s.Function('f')(t)
for m in [2,3]:
    X=h**s.Rational(m,2)*s.cos(m*p); Y=h**s.Rational(m,2)*s.sin(m*p)
    W=e*f.diff(t)*(Y/(m*(m+1))+e*f*X*Y/(2*m*(2*m+1)))
    ck('W'+str(m),lap(W)+(1+e*f*X)*e*f.diff(t)*Y)
    ck('flux'+str(m),s.integrate(h**m,(z,-1,1))/4-({2:s.Rational(4,15),3:s.Rational(8,35)}[m]))
q=s.Function('q')(t,z)
g=s.diag(s.exp(2*q),s.exp(2*q)/h,h)
gi=s.diag(s.exp(-2*q),s.exp(-2*q)*h,1/h)
R=sum(gi[i,i]*ric(i,i) for i in G)
ck('Brill curvature',s.exp(2*q)*R-2+2*(q.diff(t,2)+h*q.diff(z,2)-z*q.diff(z)))
ck('Brill Laplacian',s.exp(2*q)*D(v)-v.diff(t,2)-lap(v)-(s.exp(2*q)-1)*v.diff(p,2)/h)
L=gi*s.Matrix([[0,0,3*h],[0,0,0],[3*h,0,0]])
for j in G:ck('Brill spin '+str(j),div(j))
