"""Verify numerical margins used in the cap, clock and strip estimates."""
from flint import arb as A, ctx
ctx.prec = 256
ctx.threads = 1
q = lambda x,y: A(x)/y
root2 = A(2).sqrt()
E = q(1,100).exp()
# Bounds after normalizing the mass and the first derivative of the action.
assert E**2 < A('1.03') and E**-2 > A('.97') and E-1 < A('.02')
assert 1-2*q(1,100) > A('.97999')
assert 1-q(204,400) > A('.48999')
assert 1-2*A('1.07')/4 > A('.46')
assert -A('1.94')*4+A('2.04')**2 < 0
assert -2*A('.49')*A('.98')/12+q(64,1000*24) < 0
assert A('2.04')**2/(2*4*A('.97')) < A('.54')
assert A('.98')**2/(2*root2) > A('.3')
assert q(2,3)*A('.3')-q(1,100)/2 > A('.18')
assert q(4,3).log() > q(1,4)
assert 1/(A('1.003')*2*root2) > q(1,4)
assert q(2,3)/4-A('.016')/root2 > q(1,8)
# Gap above the lower envelope at the bottom of the two-step path.
assert 2*q(3,5)**q(3,2)/(3*root2) + q(4,3) - q(7,5) > 0
# Bounds in the cylinder chart for radius at least four and on [3,4].
assert 2*q(1,1000)*3*4*12*2*root2 < 1
assert 2*q(1,1000)*q(10,3)*9*18*2*root2 < A('3.06')
assert A('3.06')/(27*A(3).sqrt())+A(6).sqrt()+3 < 6
eps=q(1,32768)
p=A('4e-7')
assert 4*(-1/(2000*eps)).exp() < p
lam=q(1,1000)
x=64*p/12
c=(1+lam*p/2)*x
h=2*(1-2*lam*p)-2*x
assert h>A('1.99') and c<A('2.2e-6')
# Bound the square-root difference by the difference of the squares over
# the sum of the roots, using j^2 = H/r and H >= h.
dj=(4*lam*p+2*x+c**2/2)/(root2+h.sqrt())/root2
assert dj<A('3e-6')
slope=p**2*2048/(220*h*h.sqrt())
assert slope<A('2e-12')
assert c/(2*h).sqrt()+(2+dj)*slope < A('2e-6')
assert c/(2*h).sqrt()+(2+dj)*slope+A(6).sqrt()*(dj+c/2)<A('1e-5')
assert (2+dj)/A('.49') < 5 and 5*eps < 1
assert 1/(1-q(1,128)) < 2
assert q(1,6)-q(48,110*8)>q(1,16)
assert 24*32*root2/110*q(2,3)+A('.004')/A(8).sqrt() < 7
assert 6*root2 < 9
R=2**40
assert 17*A(R).sqrt() < eps*(R-2)
print('PASS cap and finite part, clock envelope, shift and cone bounds, large-turn inclusion')
