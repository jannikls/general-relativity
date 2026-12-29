"""Count possible crossings from .434 to .435 by exact Descartes variation."""
from sympy import symbols,Poly,prod,diff,resultant,Rational as R
from math import comb
r,w=symbols('r w')
b=R(63,64)
roots=b,1,3,-4-b
f=-prod(r-u for u in roots)
H=Poly(f,r).nth(2)
d=diff(f,r)
n=r*d-4*f
J=d*n-2*diff(n,r)*f
P=16*f*w*(H+w)-n*n
U=(r*r+w)*(H+w)+n/4
B=J*(H+w)**2*(b*b+w)**2-r*d.subs(r,b)**2*U**2
res=resultant(P,B,w)
def variations(poly,a,c):
    # Numerator coefficients after r=(a+c*t)/(1+t).
    p=Poly(poly,r)
    N=p.degree()
    coef=[0]*(N+1)
    for i in range(N+1):
        for j in range(i+1):
            t=p.nth(i)*comb(i,j)*a**(i-j)*c**j
            for k in range(N-i+1):
                coef[j+k]+=t*comb(N-i,k)
    assert coef[0]*coef[-1]!=0
    signs=[bool(v>0) for v in coef if v]
    return sum(u!=v for u,v in zip(signs,signs[1:]))
a,c=R('1.0111'),R('1.013')
assert variations(J,1,3)==0 and J.subs(r,1)>0
assert variations(n,1,3)==1 and n.subs(r,c)>0 and n.subs(r,3)<0
assert P.subs({r:a,w:R('.435')**2})<0<P.subs({r:c,w:R('.434')**2})
print('The physical sheet is strictly decreasing in radius, and contains [.434,.435] within',a,c)
assert variations(res,a,c)==1
print('One possible radius by resultant of degree',Poly(res,r).degree(),'with one Descartes variation')
# Rational interval for w(r) via monotone product, signs of B at ends.
for x,sign in [(a,-1),(c,1)]:
    lo,hi=R(0),R(1)
    for _ in range(50):
        mid=(lo+hi)/2
        if P.subs({r:x,w:mid})<0: lo=mid
        else:hi=mid
    def terms(t):
        return J.subs(r,x)*(H+t)**2*(b*b+t)**2,x*d.subs(r,b)**2*U.subs({r:x,w:t})**2
    l,u=terms(lo),terms(hi)
    assert l[0]>u[1] if sign>0 else u[0]<l[1]
    print('sign of lambda^2 - kappa_b^2 at',x,sign)
