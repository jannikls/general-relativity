"""Model connection reduction. This tests the diagonal throat equation, not the KN coupling."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from sympy import symbols, I, factor, simplify, diff, sinh, pi, exp, expand, cancel
from flint import arb as A, acb as C, ctx
ctx.threads=1
u,x,e,H,d,s=symbols('u x e H d s',real=True)
# z=(1+u)/(1-u); div (z^2-1) grad = (1-u)^2 (u Y')'
# lambda_eff = H(H-1)+e^2. Divide Y by u^b(1-u)^H.
b=-I*(x+e)/2
z=(1+u)/(1-u)
la=H*(H-1)+e**2
p=b/u-H/(1-u)
V=(x+e*z)**2/(z*z-1)-la
coeff=[u*(1-u),(1-u)*(1+2*u*p),(1-u)*(u*(p*p+diff(p,u))+p)+V/(1-u)]
a1,a2,c=H-I*x,H-I*e,1-I*(x+e)
target=[u*(1-u),c-(1+a1+a2)*u,-a1*a2]
for j,(got,want) in enumerate(zip(coeff,target)):
    v=cancel(got-want)
    assert v==0
    print('Gauss residual',2-j,v)
near=exp(2*pi*s*d)*sinh(pi*(x+2*s*d))/sinh(pi*x)
pred=4*pi*s/(1-exp(-2*pi*x))
assert simplify((diff(near,d).subs(d,0)-pred).rewrite(exp))==0
print('first log derivative residual 0')
for bits in [256,512]:
    ctx.prec=bits
    # Finite channel check, including the slowly varying Gamma moduli
    for j in [1,2]:
        for xs in ['-.05','.7']:
            h=A(j+1); t=A(xs);sig=A('1.2'); step=A('1e-18')
            def factor_at(b):
                k=2*sig*b
                he=(1+((2*h-1)**2-4*k*k).sqrt())/2
                B=C(1,-(t+k)).gamma()*C(2*he-1).gamma()/(C(he,-t).gamma()*C(he,-k).gamma())
                return (t+k)/abs(B)**2*(A.pi()*k).exp()*abs(C(h,-k).gamma())**2
            diffq=(factor_at(step)-factor_at(-step))/(2*step*factor_at(A(0)))
            goal=4*A.pi()*sig/(1-(-2*A.pi()*t).exp())
            print(bits,j,xs,'central difference minus slope',(diffq-goal).str(12))
            assert abs(diffq-goal)<A('1e-29')
