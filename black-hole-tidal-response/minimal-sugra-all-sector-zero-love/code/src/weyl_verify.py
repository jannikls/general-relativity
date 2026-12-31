"""Equal rods and the weighted scalar residual in independent coordinates."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
import sympy as s
x,y,S=s.symbols('x y S')
Y=1-y*y
R=(x*x-1)*Y
def check(e):
    num=s.together(e).as_numer_denom()[0]
    assert s.rem(num,S**2-x*x+y*0+Y,S)==0
rad=[x+y,S,x-y]
z=[x*y+1,x*y,x*y-1]
a=[(1+v/w)/2 for v,w in zip(z,rad)]
b=[-1/(2*w) for w in rad]
# rho U_rho and U_z
A=[a[0]-a[1],a[1]-a[2],1-a[0]+a[2]]
B=[b[0]-b[1],b[1]-b[2],b[2]-b[0]]
u=(-1+sum(i**2-R*j**2 for i,j in zip(A,B)))/2
v=sum(i*j for i,j in zip(A,B))
G=(x+1)**2/(x*x-y*y)*(x+S)/(2*S)
def d(f,w):return f.diff(w)+w/S*f.diff(S)
check(d(G,x)/(2*G)-x*u/(x*x-1)-y*v)
check(d(G,y)/(2*G)+y*u/Y-x*v)
W=[(x+j*y+S-1)/(x+j*y+S+1) for j in (1,-1)]
check(W[0]*W[1]-(x-1)/(x+1))
check(G*W[0]*W[1]*(x*x-y*y)/(x*x-1)-(x+S)/(2*S))
for j in range(2):
    # rho^2 = (x^2-1)Y; on the rod x=1
    assert s.factor((d(W[j],x)/(2*Y*G)).subs(x,1).subs(S,(2*j-1)*y))==s.Rational(1,8)
    assert s.factor((G*W[0]*W[1]).subs(y,2*j-1).subs(S,x))==1
print('Weyl gradients, circle products, scalar operator, rod and axis periods PASS')
import moments
# Test representative basis terms, by analytic monomial drift formula.
t=S/x
def lap(f):return d((x*x-1)*d(f,x),x)+d(Y*d(f,y),y)
check(lap(S)-2*(x*x-y*y)/S)
check(lap(t)-2*Y/(x*x*t)+2*t/x**2)
for m in (1,3):
    for n,k,h in [(3,2,0),(-4,1,1),(-2,4,0),(-1,0,1),(2,1,0)]:
        def phi(n,k,h):return x**n*y**k*t**h
        f=phi(n,k,h)
        direct=Y*lap(f)-2*m*y*Y*d(f,y)-m*(m+1)*Y*f-m*m*(1/t-1)*f/2
        w=moments.op({(n,k,h):1},m)
        check(direct-sum(s.Rational(str(z))*phi(*a) for a,z in w.items()))
print('operator monomial spot checks PASS')
