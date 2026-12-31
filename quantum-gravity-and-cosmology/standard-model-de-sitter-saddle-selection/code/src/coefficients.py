"""Exact coefficient checks for the simplified monotonicity and volume proofs."""
if not __debug__: raise RuntimeError("Run without -O")
import sympy as s
z,u,a=s.symbols('z u a')
A=3*(4*z*z+6*z+1)*(8*z**4+16*z**3+12*z*z-3)
B=(2*z+1)*(2*z*z+6*z+3)**2
U=A*(2*z*z+2*z+1)**2
V=4*z*z*(1+z)**2*B
D=z*(z+1)*(2*z*z+6*z+3)
def coeffs(p):
    return s.Poly(s.cancel(p),z).all_coeffs()[::-1]
def bracket(a,b):
    return a.diff(z)*b-a*b.diff(z)
assert coeffs(bracket(A,B)/(48*D))==[15,72,159,220,180,72,8]
assert coeffs(bracket(U,V)/(24*D*(2*z*z+2*z+1)))==[
    9,108,558,1572,2976,5328,10376,17040,19536,14528,6528,1536,128]
H=1+4*u-u*u
P=u**4+4*u**3-6*u**2+12*u-3
K=3*H*P/(3-u*u)**2/(1-u*u)
w=2*u/(1+u*u)
v=H**2/(8*u*(3-u*u))
assert not s.cancel(v.diff(u)-H*P/(8*u*u*(3-u*u)**2))
x=K/(9*w*w-4)
F=s.cancel(x.diff(u)*2*(1-u*u)**2*(3-u*u)**3*((1+u*u)**2-9*u*u)**2/(3*u*(1+u*u)))
assert s.Poly(F,u).all_coeffs()==[7,-48,324,-32,-1989,2064,-536,-2736,4389,-32,-876,144,-39]
assert [s.sign(i) for i in coeffs((1+z)**12*F.subs(u,z/(1+z)))]==[-1]*8+[1]*5
assert x.diff(u).subs(u,s.Rational(1,2))==-s.Rational(20,121)
assert x.diff(u).subs(u,s.Rational(51,100))>0
N=8*a**6-24*a**5+34*a**4-24*a**3+8*a**2+4*a-3
D=4*a**6-6*a**4+8*a**3-6*a**2+1
assert s.Poly(D,a).count_roots(0,s.Rational(1,2))==0
assert s.Poly(N.diff(a)*D-N*D.diff(a),a).count_roots(0,s.Rational(1,2))==1
def moment(j):
    return s.integrate(u**(j+1),(u,0,1-a))+s.integrate((2-2*a-u)*u**j,(u,1-a,1))
mom=[moment(j) for j in range(3)]
M=s.Matrix(2,2,lambda i,j:mom[i+j])
b=2*s.Matrix([3-2*a,2-2*a])
assert not s.cancel(b.dot(M.inv()*b)+24*N/D)
print('Two derivative brackets, fold polynomial and signs, toric moments and root count verified')
