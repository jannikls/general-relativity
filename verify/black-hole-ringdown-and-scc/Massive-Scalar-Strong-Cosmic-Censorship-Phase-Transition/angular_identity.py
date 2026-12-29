if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Recompute the change of independent variable and Jacobi coefficients over Q."""
import sympy as sp
def verify():
    N=0
    def zero(name,e):
        nonlocal N
        assert sp.cancel(e)==0,name
        N+=1
        print('identity',name)
    x,z,s,j,n=sp.symbols('x z s j n')
    b=sp.Rational(63,64)
    roots=(b,sp.Integer(1),sp.Integer(3),-4-b)
    d=roots[-1]
    L=2/sum(h*h for h in roots)
    def res(h):return h*h/(L*abs(sp.prod(h-y for y in roots if y!=h)))
    H,A,B=map(res,roots[:3])
    C=(1-d)/2
    D=C*(3-b)/(b-d)
    R=sp.sqrt(D)
    r=(3*C+d*x)/(C+x)
    h=1/(2*L*(b-d))
    De=sp.factor(-L*sp.prod(r-y for y in roots))
    dx=sp.diff(r,x)
    P=x*(x-1)*(x-D)
    # Pull back d/dr(Delta dR/dr)-V R=0, divide out the radial gauge.
    W=-B/x+A/(1-x)-H/(D-x)
    u=1/(C+x)+z*W
    adv=sp.cancel(sp.diff(De,x)/De-sp.diff(dx,x)/dx)
    V=j+s*r*r+z*z*r**4/De
    drift=sp.cancel(P*(adv+2*u))
    potential=sp.cancel(P*(sp.diff(u,x)+u*u+adv*u-V*dx*dx/De))
    E=A-H
    U=D*A-H
    N0=B*(D+1)+U
    q=18*L*h-D/C
    M=h*(2*L-s)*r*r
    zero('pulled back drift',drift-P.diff(x)-2*z*P*W)
    zero('pulled back potential',potential-(x-q-h*j+z*sp.diff(P*W,x)-4*B*z*z*(U-E*x)+M))
    # Negative transformed operator acting on x^n, divide out x^n.
    symbol=sp.Poly(sp.cancel(x*(-P*n*(n-1)/x**2-drift*n/x-potential+M)),x)
    assert symbol.degree()==2
    minus,diag,plus=[symbol.nth(i)*R**(i-1) for i in range(3)]
    plus=plus.subs(n,n-1)
    zero('diagonal',diag-((1+D)*n*(n+1)+q+h*j-(2*n+1)*N0*z+4*B*U*z**2))
    zero('down',minus+R*n*(n-2*B*z))
    zero('up',plus+R*(n-2*B*z)*(n-2*E*z))
    g,t,k,a=sp.symbols('g t k a',real=True)
    edge=sp.expand((minus.subs(z,g+sp.I*t)+plus.subs(z,g-sp.I*t))/2)
    I,J=R*(2*B+E),2*R*B*E
    def loss(i):return R*i*i-I*g*i+J*g*g
    zero('edge real',edge.coeff(sp.I,0)+loss(n)-J*t*t)
    zero('edge imag squared',edge.coeff(sp.I)**2-D*E**2*(n-4*B*g)**2*t*t)
    row=diag.subs(z,g+sp.I*t).expand().coeff(sp.I,0)-a-2*k-(loss(n)-k)-(loss(n+1)-k)
    zero('combined charges',row-(h*j+(R-1)**2*n*(n+1)+q-R-a-(2*n+1)*(N0-I)*g-2*J*g**2+4*B*U*(g**2-t**2)))
    X,w,d0=sp.symbols('X w d')
    Z=(1+w)**2-w*X
    f=((3+d0*w)**2-3*d0*w*X)/Z
    chord=(f.subs(X,4)-f.subs(X,0))/4
    zero('secant',f.subs(X,0)+X*chord-f-chord*w*X*(4-X)/Z)
    # Real and imaginary components from multiplication by conjugate denominator
    re=(3+d0*w*w+(3+d0)*w*(1-X/2))/Z
    im2=(3-d0)**2*w*w*X*(4-X)/(4*Z**2)
    zero('circle imaginary square',re**2+im2-f)
    y,p=sp.symbols('y p')
    zero('tail loss square',p*n*(n+1)-2*n*y-((p*n-y)**2/p+p*n-y*y/p))
    print('PASS symbolic',N)
if __name__=='__main__':verify()
