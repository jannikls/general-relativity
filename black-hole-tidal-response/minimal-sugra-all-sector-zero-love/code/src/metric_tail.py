"""Check contamination of raw log metric matching for an imposed external polynomial."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
from sympy import symbols,legendre,Rational as R,integrate,expand,Poly
y,u=symbols('y u')
d=R(2,3); t=2
h=[1,t,R(1,3),-9]
g=[1,1,-1,R(1,2)];f=[-1,1,1,R(1,2)]
def trunc(a):return sum(c*u**k for (k,),c in Poly(a,u).terms() if k<=5)
V,K,L,N=[h[i]+sum((g[i]+(-1)**j*f[i])*legendre(j,y)*(d/2)**j*u**(j+1) for j in range(5)) for i in range(4)]
I=trunc(V*L**3+R(3,4)*L**2*K**2-2*N*K**3-3*V*K*L*N-V**2*N**2)
# derivative along h from homogeneity = 4 I - derivative in pole strengths
def deriv_h():
    return trunc(h[0]*(L**3-3*K*L*N-2*V*N**2)+h[1]*(R(3,2)*K*L**2-6*N*K**2-3*V*L*N)+h[2]*(3*V*L**2+R(3,2)*K**2*L-3*V*K*N)+h[3]*(-2*K**3-3*V*K*L-2*V**2*N))
z=deriv_h()
for j in range(6):
    a=expand(z).coeff(u,j)/I.coeff(u,0)
    z=expand(z-a*u**j*I)
    if j==0:assert a==4
contact=R(5,8)*integrate(expand(legendre(2,y)**2*a),(y,-1,1))
shift=-R(18,13)*d**4/8
print('4D log metric, divided by leading -2, u=1/r')
print('fixed-pole source at r^-3 P2',contact,'shift',shift,'raw total',contact+shift)
assert contact!=0
