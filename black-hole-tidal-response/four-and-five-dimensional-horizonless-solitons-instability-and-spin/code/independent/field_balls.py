"""Directed numerical comparison with the uncleared source expressions."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
from flint import ctx,arb as R
from itertools import combinations
from math import prod
ctx.prec=384;ctx.threads=1
def check(name,a,b):
    if not ((a-b).contains(0) and abs(a-b)<R(2)**-300):
        raise ArithmeticError(name,a,b)
    print(name,'OK')
def verify(label,K,p,r,x,W,omega):
    d=p*p-1
    e1,e2,e3,e4=[sum(prod(q) for q in combinations(K,i)) for i in range(1,5)]
    m=(e3/e1-1)/2; j=d*e1/4
    D2=m*m+d*(e4-e2+1)/4-j*j
    G=r*r+d-p*p*x*x
    def odd(X,w):
        return ((w+4*j*j*(r-1)**2)/G-G-4*m*r-d*(e2-2)-4*j*j)/(4*p*X)
    D=odd(x,W(x))
    check(label+' odd parity',D,odd(-x,W(-x)))
    check(label+' dipole',D*D,D2)
    check(label+' twist',abs(omega),abs(2*p*j*(r-1)*(1-x*x)/G))
    print(label,'M,D,|J|',*[v.str(15) for v in [m,D,abs(p*j)]])
def bolt():
    p=R(2);m=R(11)/4;N=R(13)/4;h=N-m;r=R(5);x=R(1)/3
    q=[R(i)/10 for i in (1,2,3)];l=prod(q)
    gam=-sum(q)/(2*h)+l*(2-(m+N)/(m+1))/(4*h**3)
    v=[(gam+i/h) for i in q]+[l/((m+1)*h**3)-3*gam-sum(q)/h]
    K=[i/(1-gam**2).sqrt() for i in v]
    def source(X):
        z=r+m; u=p*X; G=r*r-1+p*p*(1-X*X)
        s=z-N-u; t=z+N+u; xi=s*t; V=xi/G
        mu=gam*(1-2*N/t)-sum(q)*z/xi+l/(2*h*h)*((-h-2*u)/xi-2*h/s**2)
        nu=p*(1-X*X)*(gam-l/(h*h*s))
        Z3=prod(1+i*j/(h*s) for i,j in combinations(q,2))
        return (Z3*V-mu**2*V**2)*G**2/(1-gam**2),(nu-p*mu*(1-X*X)*V)/(1-gam**2).sqrt()
    verify('running',K,p,r,x,lambda X:source(X)[0],source(x)[1])
def hps():
    p=R(2);r=R(3);x=R(1)/4;m=-R(3)/4;n=(m*m+3).sqrt();q=(R(1)/2).sqrt()
    def plus(i,j):return (m+1)**i+q**j*(m-1)**i
    def sub(i,j):return (m+1)**i-q**j*(m-1)**i
    B=sub(2,6);W=sub(1,6)**2-4*q**6*p**2;L=plus(1,6)
    if not (B<0 and W<0 and W/B>0): raise ArithmeticError()
    e=4-4*p*p; a=2*q*q-sub(1,4)
    K=[q*(W/B).sqrt()*i/((1-q*q)**3).sqrt()/L for i in (a,a,a,8*q*q-3*a)]
    def source(X):
        G=r*r-1+p*p*(1-X*X); z=n*r-p*m*X
        f1=G+q*q*2*m/(n*(1-q*q)*B*L*L)*(sub(2,4)*L*L*z+4*q**4*n*n*((1-q*q)*(m*m-1)*L/m-sub(2,8))*z+e/(4*m)*(L*L*(p*X*sub(2,4)-n*plus(2,4))+4*q**4*n*n*(n*plus(2,8)-p*X*sub(2,8))))
        f2=-q*(W/B).sqrt()/((1-q*q)**3).sqrt()/L**2*(2*(1-q**4)*B*z+q**4*e*(n*sub(1,2)-p*X*plus(1,2)))
        Z=G+(1+q*q)*W/(n*(1-q*q)*L*L)*(2*m*z+e/2*(p*X+n*(1+q**4)/(1-q**4)))
        omega=p*q**3*e*(W/B).sqrt()*(r-1)*(1-X*X)/(((1-q*q)**3).sqrt()*L*G)
        return Z*f1-f2*f2,omega
    verify('HPS both negative',K,p,r,x,lambda X:source(X)[0],source(x)[1])
def grs():
    p=R(2);P=R(5);Q=R(9);a=R(5)/4;s=R(3)/4;b=R(13)/12;t=R(5)/12
    h=(P+Q+1).sqrt();r=R(4);x=R(1)/7
    K=[h*(a*b+i*j*s*t)+(P+1).sqrt()*(i*s*b+j*a*t) for i in (-1,1) for j in (-1,1)]
    def source(X):
        f=r*r-1+p*p*(1-X*X)
        A=f+2*P*(r-1+p*p*(1+X));B=f+2*Q*(r-1+p*p*(1-X))
        C=2*(1+P).sqrt()*p*3/(P-3)*(r-1+(1+P)*(1-X))
        G=(A*f-C*C)/B
        J=(P*(P+1)*p*p*9/(P-3)).sqrt()
        return A*(B*a*a*b*b-f*(a*a*t*t+b*b*s*s)+G*f/A*s*s*t*t),2*J*a*b*(1-X*X)*(r-1)/f
    verify('unequal GRS',K,p,r,x,lambda X:source(X)[0],source(x)[1])
bolt();hps();grs()
print('PASS',ctx.prec)
