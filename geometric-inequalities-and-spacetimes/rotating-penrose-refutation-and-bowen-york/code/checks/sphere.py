"""Laurent substitution z=(X+1/X)/2. Exact rational convolution, no grids."""
from flint import fmpq as Q,fmpq_poly as P,arb as A,ctx
from math import factorial
from fractions import Fraction
from integrity import T
ctx.prec=260
def dec(x):
    a=Fraction(x);return Q(a.numerator,a.denominator)
def ball(x):return A(0,abs(A(x)).upper())
def norm(p):return sum(map(abs,p.coeffs()))
def lift(poly,n):
    # Return X^n poly(cos theta), X=exp(i theta)
    t=P([Q(1,2),0,Q(1,2)])
    assert poly.degree()<=n
    return sum((t**i).left_shift(n-i)*b for i,b in enumerate(poly.coeffs()))
def avg(p,n):
    assert p.degree()<=2*n and n%2==0
    return sum(p[i]/(1-(i-n)**2) for i in range(0,2*n+1,2))
def expseries(p,n,N):
    R=P([1])
    for k in range(N,0,-1):
        R=R*p/k+P([1]).left_shift(n*(N+1-k))
    a=norm(p)
    assert a<2
    return R,8*a**(N+1)/factorial(N+1)
def rt(name,mut=False,proposal=None):
    a=proposal or (T/'inputs'/(name+'.in')).read_text().split()
    l,e,n=map(int,a[:3]);assert name==f'rt{l}{e}' and n==(52 if proposal else 48) and len(a)==n+4
    q=sum(P.legendre_p(k)*dec(j) for k,j in enumerate(a[3:]))
    if mut:q+=Q(1,10**9)
    p=P.legendre_p(l)*Q(e,10)
    r=P([1,0,-1])
    d=lift((r*q.derivative()).derivative()-1-l*(l+1)*p,n)
    # e^a is bounded by 8 on |a|<=2. Use a derivative floor 1/8.
    arg=lift(2*p-q,n);N=30
    E,t=expseries(arg,n,N)
    err=norm(d.left_shift((N-1)*n)+E)+t
    shift=8*err
    if shift>Q(1,10**(13 if proposal else 16)):raise ValueError('RT residual '+str(A(err)))
    assert norm(arg)+shift<2
    mass,t=expseries(lift(2*p,n),n,N)
    num,u=expseries(lift(2*p+2*q,n),n,N)
    ratio=(A(avg(num,n*N))+ball(u))*ball(2*shift).exp()/(A(avg(mass,n*N))+ball(t))**3
    assert ratio>1
    print(name,'residual <=',A(err).str(10),'ratio',ratio.str(33),'percent',((ratio-1)*100).str(18),flush=True)
def extreme(mut=False,proposal=None):
    a=proposal or (T/'inputs/extreme.in').read_text().split()
    deg=2*int(a[0]);assert deg==(52 if proposal else 64) and len(a)==deg//2+2
    g=sum(P.legendre_p(2*k)*dec(j) for k,j in enumerate(a[1:]))
    if mut:g-=Q(1,10**12)
    r=P([1,0,-1])
    eq=g**7*((r*g.derivative()).derivative()-g/4)+9*r/4
    lo=1-norm(lift(g-1,deg));assert lo>Q(1,2)
    eps=norm(lift(eq,8*deg))/lo**7
    if eps>Q(1,10**(13 if proposal else 24)):raise ValueError('extreme residual '+str(A(eps)))
    delta=4*eps
    def integral(p):return sum(p[i]/(i+1) for i in range(0,p.degree()+1,2))
    E=integral(g**2/4+r*g.derivative()**2)
    # |G^4-g^4| <= 32 delta. Use energy equation as tested by g.
    assert 2-lo+delta<2
    R=A(integral(g**4))+ball(32*delta)
    M=A(Q(8,3)*E)+ball(Q(16,3)*eps+36*delta/(lo-delta)**7)
    C=(M**2-R/4-1/R)*R**3
    print('extreme eps',A(eps).str(12),'R2',R.str(32),'M',M.str(32),'C',C.str(32))
    print('cap',(1/R**2).str(30),'spin',(1/M**2).str(30),'RP',(M/(R/4+1/R).sqrt()).str(30))
    assert 1/R**2<A('0.17387') and C>A('0.83894165') and C<A('0.83894166')
if __name__=='__main__':
    extreme()
    for name in ('rt21','rt23','rt33'):rt(name)
