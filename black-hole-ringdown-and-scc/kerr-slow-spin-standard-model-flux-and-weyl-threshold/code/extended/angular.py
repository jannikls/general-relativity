"""A separate ground-state witness. Only a trial vector comes from floating point."""
import numpy as np
from flint import arb as A,ctx
ctx.prec=256
size=96
freq=3
def demand(ok):
    if not ok: raise ArithmeticError
def xmul(v):
    return [((v[k-1]*A(k).sqrt() if k else A(0))+
              (v[k+1]*A(k+1).sqrt() if k+1<len(v) else A(0)))/A(2*freq).sqrt() for k in range(len(v))]
def norm(v):return sum(u*u for u in v).sqrt()
def value(v,x):
    a=(A(freq)/A.pi()).sqrt().sqrt()*(-freq*x*x/2).exp()
    b=A(0)
    y=A(0)
    for k,c in enumerate(v):
        y+=a*c
        a,b=(x*A(2*freq).sqrt()*a-A(k).sqrt()*b)/A(k+1).sqrt(),a
    return y
for j,l,correct,old in [(1,'1',94,4533),(2,'1.3',109,7206),(4,'1.8',129,9070)]:
    # Produce a proposal by diagonalizing the projected oscillator.
    n=size+4
    a=np.diag(np.sqrt(np.arange(1,n)/(2*freq)),1)
    x=a+a.T
    h=np.diag(freq*(2*np.arange(n)+1))+np.linalg.matrix_power(x,4)-freq**2*(x@x)+2*j*x
    v=list(map(A,np.linalg.eigh(h[:size,:size])[1][:,0].tolist()))+[A(0)]*4
    length=norm(v);v=[r/length for r in v]
    x=xmul(v); xx=xmul(x); xxxx=xmul(xmul(xx))
    hv=[freq*(2*k+1)*v[k]+xxxx[k]-freq**2*xx[k]+2*j*x[k] for k in range(n)]
    E=sum(w*r for w,r in zip(v,hv))
    res=norm([a-E*b for a,b in zip(hv,v)])
    l=A(l)
    # x^4 >= 2*l*x^2-l^2. The second oscillator energy is an explicit separator.
    Y=l*l+j*j/(2*l)
    second=3*(2*l).sqrt()-Y
    demand(E+res<second and res<A('1e-10'))
    # choose ground-state phase. Norm of trial minus ground <= 2r/gap,
    # norm of derivative <= sum of both individual derivative bounds.
    err=(4*res/(second-E)*(E+res+Y).sqrt()).sqrt()
    print('j',j,'E',E.str(22),'residual',res.str(8),'second >=',second.str(8),'point error',err.str(8))
    def mass(z):
        return sum((value(v,t)+A(0,err))**2 for t in (z,-z))
    u=mass(A(3));w=mass(3/A(8).sqrt())
    print('correct',u.str(16),'old',w.str(16))
    demand(u*10**6<correct and w*10000>old)
print('PASS independent all three strict separations')
