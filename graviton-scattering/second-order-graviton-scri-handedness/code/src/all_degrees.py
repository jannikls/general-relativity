"""Prove the Legendre trilinear reduction in arbitrary degrees by transfer of derivatives."""
from sympy import symbols, diff, cancel, expand, factor, Rational
x,a,b,u,v,h,k=symbols('x a b u v h k')
p=1-x*x
def D(f):
    return cancel(diff(f,x)+v*diff(f,u)+k*diff(f,h)+
        (2*x*v-a*u)/p*diff(f,v)+(2*x*k-b*h)/p*diff(f,k))
def L(f):return -D(p*D(f))
def shift(f):return (a+b)*f-L(f)
def last(f):return (a+b-2)*f+L(f)
integrand=D(D(p**3*D(v)*D(k)))
ng=a*b*(a+b-2)*u*h-Rational(1,4)*shift(shift(last(u*h)))
print('arbitrary-degree pointwise polynomial residual',factor(integrand-ng))
assert cancel(integrand-ng)==0
norm=D(D(p**2*D(v)))
print('angular norm polynomial residual',factor(norm-a*(a-2)*u))
assert cancel(norm-a*(a-2)*u)==0
