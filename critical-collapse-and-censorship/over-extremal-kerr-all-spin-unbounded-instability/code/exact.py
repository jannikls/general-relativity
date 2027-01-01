"""Characteristic zero identities, no numerical eigenvalue inputs."""
import sympy as S
from fractions import Fraction as Q
from math import factorial as f,comb
from modes import *
z,t=S.symbols('z t')
u=S.Function('u')(z)
p=1-z*z
def operators(s):
    # t=i*gamma. Strip sin^s from both domains.
    def H(a,v):
        return S.expand(-p*v.diff(z,2)+2*(s+1)*z*v.diff(z)+(s*(s+1)-t*t*z*z+2*a*t*z)*v)
    def D(v):
        v=S.expand(p**s*v)
        for _ in range(2*s):v=S.expand(v.diff(z)+t*v)
        return v
    assert S.expand(D(H(s,u))-H(-s,D(u)))==0
def algebra():
    a,r,k,s,w,m,E=S.symbols('a r k s w m E')
    d=r*r-2*r+a*a; q=r*r+a*a; x=r-1
    P=-r*(r**3+a*a*(r+2))
    h=2*r-x*q/d
    assert S.cancel(a*a*d-q*q-P)==0
    assert S.cancel(q*P.diff(r)/2-P*q.diff(r)+a*a*d*h)==0
    assert S.cancel((k*q-s*x)**2/d+4*s*k*r-s*s-a*a*k*k+k*k*P/d-2*s*k*h+s*s*(a*a-1)/d)==0
    # logarithmic derivative of the two shooting gauges for u
    K=q*w-a*m
    potential=-(K-S.I*s*x)**2/d-4*S.I*s*w*r+E-s*s+a*a*w*w-2*a*m*w
    for j in (1,-1):
        v=j*(S.I*K+s*x)/d
        assert S.cancel((d*v).diff(r)+d*v**2-potential-
            (2*j*S.I*w*(1+2*j*s)*r+j*s*(j*s+1)+2*a*m*w-a*a*w*w-E))==0
    nu=S.Symbol('nu')
    g=(nu*z-s)/p
    assert S.cancel((p*g).diff(z)+p*g*g-(nu**2+s*s-2*s*nu*z)/p+nu*(nu-1))==0
    # Bilinear, without complex conjugation
    L=S.Symbol('L')
    V=nu*nu+s*s-2*s*nu*z
    assert S.cancel(2*(p*u.diff(z))*(V/p-L)*u-((V-L*p)*u**2).diff(z)+2*(L*z-nu*s)*u**2)==0
def poly(s,l,n):
    N=l+1+n
    c=[Q(0)]*(n+3);c[n]=Q(1)
    for k in range(n-1,-1,-1):
        c[k]=((k+2)*(k+1)*c[k+2]-2*s*(k+1)*c[k+1])/((n-k)*(N+l-k))
    for k in range(n+1):
        assert (k+2)*(k+1)*c[k+2]-2*s*(k+1)*c[k+1]+(-k*(k-1)+2*(N-1)*k+l*(l+1)-N*(N-1))*c[k]==0
    # residue of u^2 at 1, epsilon stripped
    d=[sum(c[j]*comb(j,i) for j in range(i,n+1)) for i in range(n+1)]
    def coeff(i):
        if i<0:return 0
        return Q((-1)**i*comb(N+s+i-1,i),2**(N+s+i))
    def residue(t):
        return (-1)**(N-s)*sum(a*b*coeff(N-s-1-i-j-t) for i,a in enumerate(d) for j,b in enumerate(d))
    B=residue(0)
    assert B and (B+residue(1))*l*(l+1)==N*s*B
    assert Q((-1)**(N-s+l+1),1)/(-2*B)==(-1)**s*Q(4**l*f(N+l)*f(l-s)*f(l+s),f(n)*f(2*l)*f(2*l+1))
def edge():
    # solve the regular angular Wronskian at c=1 on the real axis
    def F(x):return angular(2,2,C(1),C(x),165).real
    l=R(2);h=R(3)
    assert F(l)*F(h)<0
    for _ in range(95):
        mid=(l+h)/2
        if F(l)*F(mid)<0:h=mid
        else:l=mid
    assert F(l)*F(h)<0
    E=l.union(h)
    r=(R(27)/4-E).sqrt(); pi=R.pi()
    H=(1+(2*pi*(r-2)).exp())/(1+(-2*pi*(r+2)).exp())
    q=(-2*pi*r).exp()
    A=R(2).sqrt()/(4*pi)
    b=A*H.log()
    c=[A*(H*((1+j*q)/(1+j*q/H))**2).log() for j in (1,-1)]
    return dict(E=str(E),r=str(r),central=str(b),modulated=[str(v) for v in c],comparison=[int(v>R('0.0974')) for v in c])
if __name__=='__main__':
    ctx.prec=int(sys.argv[1])
    algebra()
    test=0
    for s in range(3):
        operators(s)
        for l in range(max(s,1),10):
            for n in range(16):
                poly(s,l,n);test+=1
    grid=[]
    for m in range(1,9):
        for N in range(m+1,m+60):
            b=Q(N*N,N*N-m*m)
            assert m*m*b/(b-1)==N*N and b>1 and b>Q((N+1)**2,(N+1)**2-m*m)
        for j in range(2,17,2):
            a=1+R(1)/10**j
            v=m*a/(a*a-1).sqrt()
            l=max(m,2);cnt=int(v.ceil().unique_fmpz())-l-1
            L=m/(2*(a-1)).sqrt()
            assert 0<cnt and L-l-1<cnt and cnt<L*a-l
            grid.append([m,l,j,cnt,str(cnt/L)])
    ans=dict(symbolic='intertwining, radial gauge, static, potential and phase, bilinear moment',polynomials=test,
             exact_spins=8*59,grid=grid,edge=edge())
    print(ans['edge'])
    emit('exact'+sys.argv[1],[ans])
