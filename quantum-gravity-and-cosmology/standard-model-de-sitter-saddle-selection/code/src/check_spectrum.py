"""Independent continuation in square shells, via the Hurwitz zeta function.
No heat transform, incomplete gamma evaluations or input from the subject."""
from mpmath import mp as m
import math
m.dps=160
def series(s,p):
    # Taylor coefficients of the shell, dividing out 4*n^(3-2*s).
    c=[m.zero]*(p+1)
    u=1-s
    a=1/u
    for k in range(p+1):
        # coefficients of z^j in (2+2z+z^2)^(u-k) by logarithmic differentiation
        b=u-k
        rmax=p-k
        d=[2**b,b*2**b]
        for j in range(2,2*rmax+1):
            d.append(((b-j+1)*d[-1]+(2*b-j+2)*d[-2]/2)/j)
        lo=m.one
        for r in range(rmax+1):
            c[k+r]+=a*m.bernoulli(2*r)*(d[2*r]-(m.ldexp(1,1-2*r)-1)*lo)
            lo*= (b-r)/(r+1)
        a*= -m.mpf('2.5')*(b)/(k+1)
    a=m.one
    for i in range(p):
        c[i+1]-=a*((-m.mpf('2.25'))**i+3*(-m.mpf('.25'))**i)
        a*=(-s-i)/(i+1)
    return c
def tail(s,j,p):
    return 4*m.fsum(c*m.zeta(2*s+2*i-3,j+m.mpf('.5')) for i,c in enumerate(series(s,p)))
def check(J,p,h):
    z0=0
    dz=m.zero
    # Finite part is a direct enumeration. Count the diagonal only once.
    for j in range(2,J):
        for k in range(2,j+1):
            w=(1+(j!=k))*(2*k+1)*(2*j+1)
            z0+=w
            dz-=w*m.log(j*(j+1)+k*(k+1)-2)
    a,b=tail(h,J,p),tail(-h,J,p)
    z0+=(a+b)/2
    dz+=(a-b)/(2*h)
    # Bound analytic truncation on |s|=1/10 using circles radius 1/2 in w, 1/16 in y.
    C=lambda r: 20*math.factorial(2*r)/m.pi**(2*r)
    def bound(n):
        return C(p)*n**(-2*p)+m.fsum(C(r)*n**(-2*r)*(16/n**2)**(p+1-r) for r in range(p+1))/(1-16/n**2)
    n=m.mpf(J)+m.mpf('.5')
    err=40*n**m.mpf('3.2')*bound(n)*(1+n/(2*p-m.mpf('4.2')))
    print('J p h',J,p,h,'analytic truncation bound on derivative',m.nstr(err,6))
    result=[z0,dz,dz-z0*m.log(4),2*dz+17*m.log(2)]
    for name,val in zip(('D0','Dprime','VW_A51','ProductPhys'),result):
        print(name,m.nstr(val,70))
    return result
a=check(64,27,m.mpf('1e-34'))
b=check(84,32,m.mpf('1e-37'))
print('max discrepancy',m.nstr(max(abs(x-y) for x,y in zip(a,b)),5))
if max(abs(x-y) for x,y in zip(a,b))>m.mpf('1e-50') or abs(45*b[0]-581)>m.mpf('1e-50'):
    raise ArithmeticError
for x in b[2:]:
    print('33 places',m.nstr(x,35))
