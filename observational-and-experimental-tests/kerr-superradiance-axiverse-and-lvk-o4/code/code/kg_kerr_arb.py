"""Infinite continued fractions. All nonintegral data enter as decimal strings or balls."""
import flint
from flint import arb as R, acb as C, ctx, arb_mat
if not __debug__:
 raise RuntimeError("Proof checks require assertions")
I=C(0,1)
def box(z,r):
 b=R(0,r)
 return C(z)+C(b,b)
def angular(e,m):
 # Schur complement of l=m, parity m,m+2,...
 assert m in (1,2,3,4) and e.abs_upper()<R(3)
 base=C(m*(m+1))
 A=box(base,R(3))
 data=[]
 for l in range(m,m+44,2):
  def g(i): return R((i+1)**2-m*m)/R((2*i+1)*(2*i+3))
  data.append((C(l*(l+1))+e*(g(l)+g(l-1)),e*e*g(l)*g(l+1)))
 for j in range(32):
  f=box(C(0),R(1)/1000)
  for v,c in reversed(data[1:]): f=1/(v-A-c*f)
  A=data[0][0]-data[0][1]*f
 assert A.is_finite()
 return A

def coeff(w,a,u,m,out,k_override=None):
 w,a,u=map(C,(w,a,u))
 b=(1-a*a).sqrt(); d=2*b; r=1+b
 assert b.real>0
 k=-I*(w*w-u*u).sqrt() if out else (u*u-w*w).sqrt()
 if k_override is not None:
  assert not out
  k=k_override
 if out: assert k.imag<0
 else: assert k.real>0
 P=(2*r*w-a*m)/d; Q=P-2*w; p=-I*P; H=1+(u*u-2*w*w)/k if k_override is None else 1+k-w*w/k; t=k*d
 B=1+2*p; A=B+1
 assert B.real>0 or abs(B.imag)>0  # no ingoing resonance, all alpha_n nonzero
 U=2*(2*p+H+t)
 V=-B*(H+t)+4*P*r*w-u*u*r*r-angular(a*a*k*k,m)-a*a*w*w+2*a*m*w
 return (A,B,U,V,2*(p+H-1),(p+H-1)**2+Q*Q,(2*t).sqrt())

def tail(c,N):
 # T_N in disk 1-s/sqrt(N) +/- K/N. Check the uniform asymptotic inequalities.
 A,B,U,V,E,F,s=c
 X=R(N).rsqrt()
 L=U-A; J=-V-B
 f=abs(A)+abs(B)*X*X; g=abs(E)+abs(F)*X*X
 amax=1+f*X*X
 y=s.real-abs(s)**2*X/2
 z=s.real-X*(abs(L)+abs(A*s)*X+abs(J)*X**2+abs(B*s)*X**3+amax*abs(s)*X/2)
 err=abs(s*(L-A))+X*(abs(F-J+A*s*s)+X*(abs(s*(J-B))+X*abs(B*s*s)))+amax*abs(s)/2
 assert y>0 and z>0
 K=(2*err/(z+y)).upper()
 h=z-K*X*amax
 assert h>0 and K*(h+y-f*X)>err
 assert 2*h>X*(f+g+f*g*X*X)
 return 1-s*X,(K*X*X).upper()

def det(w,a,u,m,out,N,positive=False):
 c=coeff(w,a,u,m,out)
 A,B,U,V,E,F,s=c
 T,r=tail(c,N)
 if positive: assert T.real>r
 # Mobius disk propagation. Keep the uncertain input disk separate from acb rounding.
 for n in range(N-1,0,-1):
  j=n*n
  al=j+n*A+B
  D=2*j+n*U-V-al*T
  T=(j+n*E+F)/D
  q=al.abs_upper()*r
  gap=D.abs_lower()-q
  if not gap>0: raise ArithmeticError(('pole',n))
  r=(T.abs_upper()*q/gap+T.rad()).upper()
  T=T.mid()
  if positive: assert T.real>r
 return V+B*box(T,r)

def horizon(a,m):
 return m*a/(2*(1+(1-a*a).sqrt()))

