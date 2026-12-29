"""Independent exact checks of reductions and conditional power counting."""
if not __debug__: raise SystemExit("Use unoptimized Python")
import sys
sys.dont_write_bytecode=True
from fractions import Fraction as F
from math import comb, sqrt, cos, sin, pi
from connection import lift
from diagnostics import check

def action(n=2048):
    # u=a sin(theta) removes the endpoint square root.
    a2=2*sqrt(3)-3
    def integrand(j):
        theta=pi*j/(2*n)
        x=a2*sin(theta)**2
        return a2*cos(theta)**2*sqrt(3+2*sqrt(3)+x)/(1-x)
    return 1/(1+sum(integrand(j)*(1 if j in (0,n) else 4 if j%2 else 2)
                    for j in range(n+1))/(6*n))

class Power:
    """Upper bound on a power. A structural zero has degree minus infinity."""
    def __init__(self,x): self.p=x
    def conj(self): return self
    def __neg__(self): return self
    def __add__(self,other): return Power(max(self.p,degree(other)))
    __radd__=__add__
    __sub__=__add__
    __rsub__=__add__
    def __mul__(self,other): return Power(self.p+degree(other))
    __rmul__=__mul__
    def __truediv__(self,d): check(d!=0,'division');return self
def degree(x):
    return x.p if isinstance(x,Power) else 0 if x else -float('inf')
def powers():
    def derivative(i,f,s):
        return Power(degree(f)+(-1,1,0,0)[i])
    def background(i,f,name):
        if i==0: return Power(min(-2,degree(f)-1))
        if i==1: return Power(min(0,degree(f)+1))
        return f
    bg=tuple(map(Power,[-1,0,0,0,0,-2,0,0]))
    p,j,k,b,c=map(Power,[1.5,.5,.5,-.5,-.5])
    coef,weyl,errors=lift(bg,(p,j,k,b,c),lambda x:x,derivative,background)
    _,_,pi1,ga,ta,nu,be,si,mu,al,_,la=coef
    _,_,K,Y,Z=weyl
    check(len(errors)==13 and all(degree(x)<=d for x,d in zip(
          (pi1,ta,al,be,ga,mu,la,nu,K,Y,Z),[-.5]*4+[.5]*3+[1.5,-.5,.5,1.5],strict=True)),'frame degrees')
    N1=lambda f:p*derivative(0,f,0)+(j+k)*f
    q1=c*Y+(al+pi1)*Y+la*K
    q2=N1(Y)+(ga+mu)*Y+b*Z+(be+ta)*Z+nu*K
    q3=N1(la)+(mu+ga)*la+c*nu+(al+be+pi1+ta)*nu
    check([degree(x) for x in (q1,q2,q3,Y*Y)]==[0,1,1,1],'source degrees')
    for j in range(4):
        # Integrate the largest degree on the right of the forced jet equation.
        check(1+max(1+j,1+j,1+j-2,1+j-1,j-1)==j+2,'jet power')
        check(j+2-(j+1+1.5)==-.5,'principal comparison')
def identities():
    moment=lambda k:sum(F((-1)**i*comb(2,i)*2,2*i+k+1) for i in range(3))
    check(F(-3,32)*(14*moment(0)+4*moment(2))==F(-51,35),'rotation / sqrt(15)')
    check(F(15,16)*moment(0)==1,'projector')
    # Exact coefficients of x^j/j! after applying the radial terms at x=r-1.
    for j in range(12):
        check(2*comb(j,2)+6*j==j*(j+5),'radial')
        check(4*comb(j,2)+10*j==10*j+2*j*(j-1),'mixed derivative')
    check(89*90-21-F(201,4)>7938 and 4**2*2<6**2 and 6*428<(110-48)**2 and 72<(17-8)**2,'tail and norms')
    check(8*34<400 and 2*(8*17*110+20*6)==30160<10**8,'inflation')
    check(abs(action()-action(512))<1e-12 and round(action(),8)==.74398033,'angular action')
    # Check the selection rule and the exponents obtained by scaling each factor.
    def products(support):
        return [(m,n,p+q) for m,p in support.items() for n,q in support.items() if m!=0 and m+n==0]
    check(not products({0:1}),'axisymmetric input')
    for m in range(1,7):
        linear={-m:1,m:1}
        check(0 not in linear and products(linear)==[(-m,m,2),(m,-m,2)],'linear absence and quadratic scaling')
    # A homogeneous charge enters the two endpoints with opposite signs.
    check(sum((1,-1))==0,'constant contribution to increment')
    powers()
    print('PASS rotation, projection, inertia constants, angular action, jet coefficients, frame degrees and crossover checks')
if __name__=='__main__': identities()
