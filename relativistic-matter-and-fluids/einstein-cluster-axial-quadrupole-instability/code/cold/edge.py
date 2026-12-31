"""Algebraic critical points by Sturm counts, interval evaluation with Arb and Acb."""
import sympy as sp
from flint import arb,acb,ctx
assert __debug__
ctx.prec=640
r=sp.Symbol('r')
k=sp.Rational(1331,1536)
u=k*(r-1)**2/r**3
w=u/(1-2*u)
d=2*k*(r-1)/r**3
B=sp.cancel(d*(1+4*w)-6*w*u)
C=sp.cancel(d*(1+2*w-w*w/2)-6*w*u)
P=sp.cancel(B+C+4*w)
Q=sp.cancel(B*C)
R=sp.cancel(r*P.diff(r)-2*(1-w)*P)
S=sp.cancel(r*Q.diff(r)-4*(1-w)*Q)
result=sp.factor(S*S-P*R*S+Q*R*R)
def ball(x):
    a,b=sp.fraction(x)
    return arb(int(a))/int(b)
def isolate(expr):
    p=sp.Poly(sp.fraction(expr)[0],r)
    assert p.eval(3)!=0 and p.eval(5)!=0
    intervals=p.intervals(eps=sp.Rational(1,10**70),inf=3,sup=5)
    assert p.count_roots(3,5)==len(intervals)
    return [(ball(x).union(ball(y)),m) for (x,y),m in intervals]
def val(expr,x):
    def poly(t):
        y=arb(0)
        for c in sp.Poly(t,r).all_coeffs():y=y*x+ball(c)
        return y
    a,b=sp.fraction(expr)
    return poly(a)/poly(b)
print('working bits',ctx.prec)
print('resultant',result)
b,c=isolate(B),isolate(C)
assert len(b)==len(c)==1 and b[0][1]==c[0][1]==1 and c[0][0]<b[0][0]
assert B.subs(r,3)>0 and C.subs(r,3)>0
print('C zero',c[0][0],'B zero',b[0][0])
crit=[]
for x,m in isolate(result):
    print('candidate',x,m)
    if x<c[0][0] or x>b[0][0]:continue
    assert x>c[0][0] and x<b[0][0] and m==1
    t=-val(S,x)/val(R,x)
    if t<0:continue
    assert t>0
    crit.append((x,t))
assert len(crit)==1
x,p=crit[0]
p0=-2*val(Q,x)/(val(P,x)+(val(P,x)**2-4*val(Q,x)).sqrt())
assert p.overlaps(p0)
# Logarithmic radial second derivative at fixed Lambda, on the root.
D2=x*(val(sp.cancel(R.diff(r)),x)*p0+val(sp.cancel(S.diff(r)),x))+2*(1-val(sp.cancel(w),x))*p0*val(R,x)
assert D2>0
K=arb(1331)/1536
def integrand(z,analytic):
    return K*(z-1)**2/z/(z**3-2*K*(z-1)**2)
def lapse(t):
    I=acb.integral(integrand,acb(t),acb(5))
    assert I.imag.contains(0)
    return (1-2*K*16/125).sqrt()*(-I.real).exp()
alpha=lapse(x)
rate=alpha*p0.sqrt()/x
for key,v in [('r_c',x),('p_c',p0),('D2',D2),('alpha_c',alpha),('Lambda_c',rate)]:
    assert v.rad()<arb('1e-50')
    print(key,v.str(56))
assert arb('.00358049005')<rate<arb('.00358049015')
print('PASS')
