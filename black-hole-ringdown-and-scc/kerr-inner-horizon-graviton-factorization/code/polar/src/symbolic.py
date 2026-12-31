"""Exact polynomial checks independent of the ball code."""
import sympy as sp
r,w,A,b,Q=sp.symbols('r w A b Q',real=True) # A=a^2, b=am
I=sp.I
D=r*r-2*r+A
K=(r*r+A)*w-b
def simp(m):
    return m.applyfunc(sp.cancel)
for s in (0,1,2):
    H=(Q-s*(s-1)-4*s*I*w*r)*D-K*K+2*I*s*(r-1)*K
    # a row [u,v] represents u Y + v Y'. Use numerator over D^n.
    def step(v,n,j):
        a,b1=v
        return sp.Matrix([[sp.expand(D*D*a.diff(r)+(-n*D.diff(r)+j*I*K)*D*a+H*b1),
                           sp.expand(D*D*(a+b1.diff(r))+((s-1-n)*D.diff(r)+j*I*K)*D*b1)]])
    def reduce_row(v):
        return v.applyfunc(lambda z:sp.cancel(z/D))
    row=sp.Matrix([[1,0]])
    for n in range(2*s):
        row=reduce_row(step(row,n,1))
    # Multiply by D^s. Denominator becomes D^s.
    drow=reduce_row(step(row,s,0))
    ddrow=reduce_row(step(drow,s+1,0))
    assert (ddrow-sp.conjugate(H)*row-(s-1)*D.diff(r)*drow).applyfunc(sp.expand)==sp.zeros(1,2)
    M=row.col_join(drow/D)
    F=Q**2+4*w*b-4*A*w*w
    C=[1,F,F*((Q-2)**2+36*w*b-36*A*w*w)+(2*Q-1)*(96*A*w*w-48*w*b)+144*(1-A)*w*w][s]
    assert simp(M.conjugate()*M-D**(2*s)*C*sp.eye(2))==sp.zeros(2)
    print('TS map and conjugate composition OK',s,flush=True)
d,h,u,s,sig,E=sp.symbols('d h u s sigma E',real=True)
# sinh=h, cosh=u
z=1+I*d*h
delta=-d*d*u*u
kk=(z*z+1-d*d)*w-(2*w-d*sig)
qq=E+(1-d*d)*w*w-2*w*(2*w-d*sig)
pot=(qq*delta+(s*s-1)*d*d-kk**2+2*I*s*(z-1)*kk-4*I*s*w*z*delta)/delta**2
P=delta*pot-sp.Rational(1,2)/u**2+h*h/(4*u**2)
target=E+sp.Rational(1,4)+w*w*(1-d*d-4-4*h*h/u**2+d*d*u*u)-(s*s-sp.Rational(1,4))/u**2+sig**2/u**2+2*s*w*d*h+2*s*sig*h/u**2
assert sp.cancel((sp.re(P)-target).subs(u**2,1+h*h))==0
print('real contour potential OK')
# Check the analytic comparison remainder without WKB assumptions.
v=sp.symbols('v',real=True,positive=True)
param={u:(v+1/v)/2,h:(v-1/v)/2}
beta=E-sp.Rational(31,4)-(14+d*d)*w*w/2
Z=w*d*v/2
remainder=(sig/u+s*h/u)**2+(w*d/(2*v)-s)**2+(sp.Rational(1,4)+4*w*w)/u**2
for spin in [-2,2]:
    assert sp.cancel((target-beta-Z**2-2*s*Z-remainder).subs(param).subs(s,spin))==0
print('two completed squares OK')
# Exact substitution of the two regular-singular powers, either horizon.
D,X=sp.symbols('D X',real=True)
rh=1+D/2
kh=2*rh*w-b
ko=2*(2-rh)*w-b
kr=kh+2*rh*w*X+w*X**2
dr=X*(X+D)
for mu in (-I*kh/D,s+I*kh/D):
    nu=s-I*ko/D
    t=mu+nu
    ld=mu/X+nu/(D+X)+I*w
    a1=2*(t+1-s)+2*I*D*w
    b0=t*(t+1-2*s)+I*D*w*(2*mu+1-s)+4*w*w*(rh+1)-2*b*w+2*s*I*w*(rh-1)-Q+s*(s-1)
    b1=2*I*w*(t+1)+4*w*w
    pot=(kr**2-I*s*dr.diff(X)*kr)/dr+4*I*s*w*(rh+X)-Q+s*(s-1)
    assert sp.cancel(2*dr*ld+(1-s)*dr.diff(X)-D*(2*mu+1-s)-X*(a1+2*I*w*X))==0
    assert sp.cancel(dr*(ld**2+ld.diff(X))+(1-s)*dr.diff(X)*ld+pot-b0-X*b1)==0
print('both indicial reductions OK')
