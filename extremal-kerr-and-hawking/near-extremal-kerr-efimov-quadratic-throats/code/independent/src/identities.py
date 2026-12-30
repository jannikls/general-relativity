"""Independent symbolic checks for the action, radial ODE, log term and tail allowances."""
import sympy as s
from tensor import O,o1,H,h1,h2,n,W,v,ric,scalar,Weyl,partial,zero
from itertools import combinations
def check():
 pairs=list(combinations(range(4),2))
 biv=s.Matrix([[v[i,k]*v[j,l]-v[i,l]*v[j,k] for k,l in pairs] for i,j in pairs])
 C=s.Matrix([[Weyl(i,j,k,l) for k,l in pairs] for i,j in pairs])
 U=(C*biv).applyfunc(s.cancel)
 w2=s.cancel(4*O**4*(U*U).trace())
 zero(w2-(h2+2-8*n**2*H)**2/3+12*n**2*h1**2,'Weyl squared')
 M=(v*ric).applyfunc(s.cancel)
 euler=w2+O**4*(s.Rational(2,3)*scalar**2-2*(M*M).trace())
 zero(euler-euler.subs(n,0)+4*n**2*partial(3,3*H*h1+2*H**2*o1/O),'Euler boundary')
 twist=s.symbols('lambda')
 grav=O**2*(-2-h2+twist**2*H/2)-w2.subs(n,twist/2)
 zero(s.diff(grav,twist).subs(twist,2)-(2*H*O**2+16*(2*H-8*H**2)/s.Integer(3)+20*h1**2/s.Integer(3))-s.Rational(16,3)*partial(3,H*h1),'angular momentum')
 print('Weyl square, twist Euler boundary and integrated gravitational charge passed')
 y,u,d,t,a,b,c,p=s.symbols('y u d t a b c p')
 f=s.Function('f')(y)
 delta=y*y-t
 A=d*(d+2)+6*u*t-4*u*d*y+2*u*(2*u-2-d)*y**2+4*u**2*y**3+u**2*y**4
 mod=6+d-u*y*(2+y)
 G=delta*f.diff(y,2)+6*y*f.diff(y)+mod*f
 integral=A*G-delta*A.diff(y)*f.diff(y)-(4*y*A.diff(y)-delta*A.diff(y,2))*f
 L=delta*f.diff(y,3)+8*y*f.diff(y,2)+(mod+6)*f.diff(y)-6*u*(1+y)*f
 zero(integral.diff(y)-A*L,'propagation')
 # Reduce the first-order inner operator on a two-dimensional solution module.
 L0=lambda g:(y*y-1)*g.diff(y,2)+6*y*g.diff(y)+c*g
 correction=a*(y-1)*f+b*(y*y-1)*f.diff(y)
 f2=(-6*y*f.diff(y)-c*f)/(y*y-1)
 result=L0(correction).subs(f.diff(y,3),f2.diff(y)).subs(f.diff(y,2),f2)
 zero(result-(6*a-2*c*b)*y*f-(2*a-4*b)*(y*y-1)*f.diff(y),'inner variation')
 zero(s.det(s.Matrix([[6,-2*c],[2,-4]]))-4*(c-6),'determinant')
 # Finite Laurent coefficient extraction at O(t) directly in the scalar equation.
 d0=-p**2-5*p-6
 c1,c2,l2,l1,r,z=s.symbols('c1 c2 l2 l1 r z')
 # r = exponent shift, d=d0-t*z. Multiply the operator by y and divide by y^(p+r*t).
 data={0:1,1:c1,2:c2,-1:t*l1,-2:t*l2}
 def coefficient(j):
  q=p+j+r*t
  return (q*(q*q+5*q+6+d0-t*z)*data.get(j,0)
         -2*u*(q+2)*data.get(j-1,0)-u*(q+4)*data.get(j-2,0)
         -t*q*(q+1)*(q+2)*data.get(j+2,0))
 sol={}
 for i,k,key in [(1,0,c1),(2,0,c2),(-2,1,l2),(-1,1,l1),(0,1,r)]:
  expr=coefficient(i).expand().coeff(t,k).subs(sol)
  sol[key]=s.factor(-expr.subs(key,0)/s.diff(expr,key))
 zero((2*p+5)*sol[r]-z-u*(2*d0-11+2*u)/(4*d0+3),'resonance')
 print('Cleared radial ODE, inner variation and resonant exponent passed')
 Q=s.Rational
 for M,disk,outer,uv,zmax,allow in [(76,90,150,20,14,23),(78,90,150,20,14,24),
       (60,98,156,500,1,14),(62,98,156,500,1,14),(124,98,156,500,1,36),(128,98,156,500,1,37)]:
  q=Q(disk,outer)**2
  tail=500*q**(M+1)*((2*M+3)/(1-q)+2*q/(1-q)**2)
  if (10+6*zmax)*uv*tail>=Q(1,10**allow):raise ArithmeticError(M)
  print('Known-series tail',M,'<',s.ceiling(tail*10**53),'e-53')
if __name__=='__main__':check()
