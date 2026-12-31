"""Full advanced Kerr pullback at a generic latitude and exact reductions."""
import sys
import sympy as s
from fractions import Fraction as F
import math
assert not sys.flags.optimize
def zero(t):
    assert s.cancel(t)==0,t
a,d,r,x,v,e=s.symbols('a d r x v e', real=True)
S=1-x**2; sigma=r**2+a**2*x**2
g=s.Matrix([[2*r/sigma-1,1,0,-2*a*r*S/sigma],[1,0,0,-a*S],[0,0,sigma,0],[-2*a*r*S/sigma,-a*S,0,S*(r**2+a**2+2*r*S*a**2/sigma)]])
# x parametrizes cos(theta) in entries only. Third component uses dtheta.
a0=s.Rational(4,5);r0=s.Rational(2,5);kap=(1-r0)/(2*r0)
omega=a0/(2*r0);l=s.Matrix([1,0,0,omega])
g0=g.subs(a,a0)
for k in (0,2,3):zero((g0.subs(r,r0)*l)[k])
# Killing horizon acceleration l^a nabla_a l_b = -1/2 partial_b l^2
zero((-s.diff((l.T*g0*l)[0],r)/2+kap*(g0*l)[1]).subs(r,r0))
f=s.sin(v)
J=s.eye(4);J[1,0]=e*s.diff(f,v)
pull=J.T*g0.subs(r,r+e*f)*J
true=pull.subs(r,r0-e*f)
moved=l-s.Matrix([0,e*s.diff(f,v),0,0])
zero((moved.T*true*moved)[0])
for i in [2,3]:zero((true*moved)[i])
for el in true[2:,2:].diff(v):zero(el)
print('All latitudes, a=4/5: Killing acceleration = -3/4 l; pulled generator null, screen-orthogonal, zero optical matrix')
q=pull[2:,2:].subs({r:r0,x:0})
opt=s.simplify((q.subs(e,0).inv()*q.diff(e).subs(e,0).diff(v))/2)
tf=opt-s.eye(2)*opt.trace()/2
sq=s.trigsimp((tf*tf).trace())
assert opt.subs(v,0)==s.diag(s.Rational(5,2),-s.Rational(9,10))
zero(sq-s.Rational(289,50)*s.cos(v)**2)
zero(sq.subs(v,0)/kap**2-s.Rational(2312,225))
zero(s.integrate(sq/kap**2,(v,0,2*s.pi))/(2*s.pi)-s.Rational(1156,225))
speed=(l.T*pull*l)[0].diff(e).subs({v:0,r:r0,x:0,e:0})
assert speed!=0
print('fixed screen',opt,'square',sq,'affine sequence',sq.subs(v,0)/kap**2,'v mean',s.Rational(1156,225))
print('fixed l norm first variation at event',speed)
if '--fixed' in sys.argv:assert sq.subs(v,0)==0,'undisplaced substitution rejected'
D,w,Q=s.symbols('D w Q', nonzero=True)
h=1+D/2;t=x; Delta=t*(t+D)
K=w*(Delta+2*(h+t))-2*a
potential=K**2-4*s.I*(h+t-1)*K+Delta*(8*s.I*w*(h+t)-Q+2)
for mu in (-s.I*(2*h*w-2*a)/D,2+s.I*(2*h*w-2*a)/D):
    nu=2-s.I*(2*(2-h)*w-2*a)/D
    S0=mu+nu
    for z in (0,s.I*w):
        u=mu/t+nu/(D+t)+z
        P=s.cancel(2*Delta*u-s.diff(Delta,t))
        R=s.cancel(Delta*(s.diff(u,t)+u**2)-s.diff(Delta,t)*u+potential/Delta)
        zero(P-(2*mu-1)*D-2*(S0-1+D*z)*t-2*z*t**2)
        A=S0*(S0-3)+4*w*(w*h-a)+4*w**2+2*s.I*D*w-Q+2
        zero(R-A-z*(2*mu-1)*D-(4*s.I*w+4*w**2+2*z*(S0-1)+(z**2+w**2)*D)*t-(w**2+z**2)*t**2)
print('Both horizon roots and both radial factorizations verified identically')
c,E=s.symbols('c E');f=s.Function('f')(x);S=(1-x)**2*f;W=4*c*x-c**2*x**2
op=-s.diff((1-x*x)*S.diff(x),x)+(4*(1+x)/(1-x)+4+W-E)*S
red=-(1-x*x)*f.diff(x,2)+(4+6*x)*f.diff(x)+(6+W-E)*f
zero(op/(1-x)**2-red)
zero(red.diff(x,2)-(-(1-x**2)*f.diff(x,4)+(4+10*x)*f.diff(x,3)+(20+W-E)*f.diff(x,2)+2*W.diff(x)*f.diff(x)+W.diff(x,2)*f))
print('Angular ground state and convexity differential identities verified')
A,B,u,v,R,z=s.symbols('A B u v R z')
occ=u**2*((R*A)**2+B**2)-2*u*v*R*A*B
zero(B**2+occ-(v*B-u*R*A)**2-(1+u*u-v*v)*B**2)
zero(A**2+occ-(v*R*A-u*B)**2-(1-R**2)*A**2-(1+u*u-v*v)*(R*A)**2)
print('Two occupation completions verified, subject to signed transmission and interference hypotheses')
# Projector telescope and elementary constants
j=s.symbols('j')
zero((((j+1)**2/B-j**2/B)/(1+j**2*(j+1)**2/B**2))-(2*j+1)*B/(B**2+j**2*(j+1)**2))
# Maximum of z_j, j=k+2, and a direct polynomial majorization of x(1+x)^2.
assert all(t>=0 for t in s.Poly(10*(j+2)*(j+3)-12*(2*j+5),j).all_coeffs())
assert all(t>=0 for t in s.Poly(6*(1+x+x**2/2+x**3/6)-x*(1+x)**2,x).all_coeffs())
assert F(25,144)/3==F(25,432)
assert F(1,1)-F(7,8)==F(1,8) and F(3,4)<F(7,8)**2
# d <= 7/8, r > 1/8, a*k=d*(1+d)/(2a) < 2; 3 < pi < 22/7.
assert F(7,8)*F(15,8)<2 and F(11,7)/F(407,432)<2
assert 1+1+F(8,5)<4
assert 2*2*2*16==128
n14=sum(F(10**j,math.factorial(j)) for j in range(15))
cap=F(128,9)*F(6,5)/20000/(6*4**6)
assert n14>20000 and cap==F(1,28800000) and cap<F(1,10**6)
print('exp(10) >',n14,'> 20000; exterior negative budget <',cap,'=',float(cap))
assert cap>F(1,10**8)
print('A 1e-8 budget cannot follow from this last rational comparison alone')
from flint import arb,ctx
ctx.prec=256
x=arb(1)/100
left=1/((2*arb.pi()*x).exp()-1)
right=2*(-6*x).exp()
assert left>right
print('x=.01 Bose factor',left,'> unrestricted putative bound',right)
assert (-4*arb.pi()).exp()<arb(1)/2
print('x >= b_n > 2 implies exp(-2 pi x) < 1/2')
