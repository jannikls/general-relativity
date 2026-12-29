"""Differentiate both currents at arbitrary jets and check the angular test."""
from sympy import symbols, diff, factor, Rational as R, I, conjugate, re

def ck(name,z):
    if factor(z)!=0:
        raise ArithmeticError(name,factor(z))
    print("ok",name)

(a,b,c,d,p,p1,q,q1,q2,q3,V,V1,f,f1,f2,g,g1,g2,X,Y,sign)=symbols(
    'a b c d p p1 q q1 q2 q3 V V1 f f1 f2 g g1 g2 X Y sign',real=True)
w=a+I*b
w1=c+I*d
norm=a*a+b*b
nw=c*c+d*d
scalar=a*c+b*d
jets={a:c,b:d,c:X,d:Y,p:p1,q:q1,q1:q2,q2:q3,V:V1,f:f1,f1:f2,g:g1,g1:g2}
def dr(z):
    return sum(diff(z,t)*z1 for t,z1 in jets.items())
J=-p*f*q*nw-p*f*q1*scalar+(V*f*q+p*dr(f*q1)/2)*norm
bulk=(p1*f*q-p*f1*q-2*p*f*q1)*nw+(q*dr(f*V)+dr(p*dr(f*q1))/2)*norm
ck('two-sided derivative for either phase',
   (dr(J)-bulk).subs({X:(V*a-p1*c+sign*(2*q*d+q1*b))/p,
                       Y:(V*b-p1*d-sign*(2*q*c+q1*a))/p}))
op=-dr(p*w1)-2*I*q*w1+(V-I*q1)*w
bulk=(p*(2*g+f1)-p1*f)*nw+2*(2*g*q-f*q1)*(a*d-b*c)+((2*g-f1)*V-f*V1-dr(p*g1))*norm
flux=-p*f*nw-2*p*g*scalar+(p*g1+f*V)*norm
ck('strip identity at arbitrary two-jets',2*re(op*conjugate(g*w+f*w1))-bulk-dr(flux))

u,m,z=symbols('u m z')
t1=z**2/(3*(2*m+3))
t0=2*(z+t1)/(m+1)
T=t0+t1*u
ck('improved angular drift',
   -(1-u*u)*(t1+T*T)+(-4+2*(m+1)*u)*T-4*z*u+(1-u*u)*z*z
   +8*z/(m+1)-(2*(m+1)-8/(m+1))*t1-(1-u*u)*(z*z-(2*m+3)*t1-T*T))
ck('drift m=1',-(1-u*u)*(2*z/3)**2+(-2+6*u)*(2*z/3)-4*z*u
   +4*z/3+(1-u*u)*(2*z/3)**2)
assert (R(2,3)+R(5,36))**2<R(2,3)

# Frequency escape. a,b,c play the roles of the residues at 1,x,c.
ck('escape',4*(a+b)*(-c-b)-4*b*(-a-b-c)+4*a*c)

# Compactified geometry. Cancel the two affine endpoint values for each residue.
x,c,h=symbols('x c h')
d=1+x+c
N=(c+d)*(1-x)
Z=(1+d)*(c-x)/N
Dp=d-x*c+2*h
Dm=c*d-x+2*h
def res(t,r):
    return -( (t*t+h)*r-1 )/((t-x if t!=x else 1)*(t-1 if t!=1 else 1)*
                             (t-c if t!=c else 1)*(t+d if t!=-d else 1))
for w,sgn in [(2/Dp,'plus'),(2/Dm,'minus')]:
    e=res(x,w)
    F=res(-d,w)
    A=res(1,w)+e
    B=-res(c,w)-e
    if sgn=='plus':
        ck('upper endpoint slope',Z*A-2*(1+x)/(N*Dp))
        ck('upper endpoint e',e-1/((c-x)*Dp))
        ck('upper endpoint f',F-1/((1+d)*Dp))
    else:
        ck('lower endpoint slope',-B-2*(c+x)/(N*Dm))
        ck('lower endpoint e',e-1/((1-x)*Dm))
        ck('lower endpoint f',F-1/((c+d)*Dm))

# Oscillatory conjugation. p=D, q=radial q, V=L.
p2=symbols('p2')
jets[p1]=p2
amp=p1/p-R(5,2)*q1/q
T=amp+I*q/p
op=p*(dr(T)+T*T)+p1*T-(I*q+p1)**2/p+4*I*q1+R(3,2)*p2-V
ck('Volterra residual',op-R(5,2)*p2+R(5,2)*(p*dr(q1/q)+3*p1*q1/q)-R(25,4)*p*(q1/q)**2+V)
print('PASS')
