from sympy import *

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

r,x,z=symbols('r x z')
t=r-1
D=t*t
K=t**4/r
B=2*t**3/r
require(simplify(diff(K,r)-3*K/r-2*B/r)==0)
require(simplify(D*diff(B,r)-(2*t-3*D/r)*B-(6-4/r)*K)==0)
def static(mixed):
    unknown=[]
    def series(start,end):
        seq=symbols('u%d:%d'%(len(unknown),len(unknown)+end-start+1))
        unknown.extend(seq)
        return sum(a*t**j for j,a in enumerate(seq,start))/r**3
    a,k,b,s=[series(j,n+3-int(mixed)) for j,n in [(3,4),(3,4),(2,3),(2,3)]]
    src=[-6*B/r,3*K/r**2+6*B/r**2,-3*D*B/r**2,6*K/r] if mixed else [0]*4
    res=[diff(a,r)-3*a/r-2*b-(6-8/r)*s,
         diff(k,r)-3*k/r+2*s-2*b/r,
         D*diff(b,r)-(2*t-3*D/r)*b-2*a-(6-4/r)*k,
         D*diff(s,r)-(2*t-3*D/r)*s+2*k-a/r]
    rows=[v for f,g in zip(res,src) for v in Poly(cancel(f-g).as_numer_denom()[0],r).all_coeffs()]
    sol,=linsolve(rows,unknown)
    values=[factor(h.subs(dict(zip(unknown,sol)))) for h in (a,k,b,s)]
    print('mixed',mixed,values)
    print('B,S near',*[cancel(y/t**2).subs(r,1) for y in values[2:]])
    print('A,K far',*[limit(y/r**4,r,oo) for y in values[:2]])
static(True)
static(False)
# Throat: t radial coordinate above, z=(r-1)/d below, x real frequency
I0=I
for degree in (2,3,4):
    p=symbols('p0:'+str(degree))
    Y=z**degree+sum(p[i]*z**i for i in range(degree))
    eq=(z*z-1)*diff(Y,z,2)-2*I*x*diff(Y,z)-degree*(degree-1)*Y
    Y=Y.subs(solve(Poly(eq,z).all_coeffs(),p,dict=True)[0])
    H=expand((z*z-1)*diff(Y,z)-2*(z+I*x)*Y)
    print('degree',degree,'poly',Y,'VH',collect(H,z),'VH(1)',factor(H.subs(z,1)))
    require(simplify(diff(H,z)-(degree*(degree-1)-2)*Y)==0)
    require(expand(H.subs(z,-1)*H.subs({z:-1,x:-x})-H.subs(z,1)*H.subs({z:1,x:-x}))==0)
    if degree==3:
        # G leading = 2 z^3 for incoming dipole, V=2
        require(expand(H.subs(z,1)*H.subs({z:1,x:-x})-Rational(4,9)*x**2*(1+x*x)**2*(4+x*x))==0)
V=Matrix([[2,2],[1,-2]])
U=Matrix([[2,-2],[2,-2]])
v=Matrix([1,1])
h=V.inv()*v
weight=diag(Rational(1,4),1)
norm=(h.T*weight*h)[0]
require(U*v==zeros(2,1) and norm==Rational(5,36))
# unit incoming amplitudes, divide the throat output norm by x^2 (1+x^2)
print('unit vector',h.T,'weight',norm)
mix=factor(16*norm*4/20)
quad=factor(16*norm*5/25)
require(mix==quad==Rational(4,9))
print('mix',mix,'direct quadrupole',quad)
# Check reduced static forcing and far scalar equation on both polarizations
require(Matrix([[2,6],[0,-2]])**2==4*eye(2))
f=Function('f');w=symbols('w')
Z=r**4*f(r)
require(expand(diff(Z,r,2)-(2/r+2*I*w)*diff(Z,r)+(6*I*w/r-4/r**2)*Z-r**3*(r*diff(f(r),r,2)+(6-2*I*w*r)*diff(f(r),r)-2*I*w*f(r)))==0)
