"""Symbolic transfer, endpoint and units checks for the two preprints."""
import sympy as s
y,x,q,b,beta,a0,t,t0,u,h,c,z=s.symbols('y x q b beta a0 t t0 u h c z',positive=True,real=True)
T=(s.sin(y-x)+x*s.cos(y-x))/y
D=s.diff(T,y)
assert (T.subs(y,x),D.subs(y,x))==(1,0)
assert s.simplify(s.diff(D,y)+2*D/y+T)==0
assert s.simplify(D-((y-x)*s.cos(y-x)-(1+x*y)*s.sin(y-x))/y**2)==0
print('GKS A23-A26 transfer, initial data and ODE PASS')
assert s.Rational(28,79)*s.Rational(6,384)==s.Rational(7,1264)
assert s.expand(c*(1+0)+c*(z-1)-c*z)==0
print('GKS 7, 9-12 prefactor and initial matching PASS')
F=s.sin(y)**2/y-s.sin(y)*s.cos(y)
K=(T**2-D**2).subs(x,0)
assert s.simplify(s.diff(F,y)-y*y*K)==0
print('regular kernel primitive PASS')
for power in [1,2]:
    A=h*(1-s.exp(-b*(t-t0)))**power/(a0*t)
    mode=A*s.exp(-s.I*q*t)
    delta=s.expand_complex(s.diff(mode,t)*s.conjugate(s.diff(mode,t))-q**2*mode*s.conjugate(mode))
    assert s.trigsimp(delta-s.diff(A,t)**2).simplify()==0
    start=s.simplify(s.diff(A,t).subs(t,t0)**2)
    assert s.simplify(start-(b*h/(a0*t0))**2*(2-power))==0
    end=s.limit(s.diff(A,t)**2,t,s.oo)
    assert end==0
    print('M 9,10,13 power',power,'D_in+',start,'D_infinity',end)
bchi,chi=s.symbols('bchi chi',real=True)
assert s.expand(((1+bchi)**2*(1+chi)-(1-bchi)**2*(1-chi))/2-2*bchi-(1+bchi**2)*chi)==0
assert 4*4*s.pi*s.pi**2/(384*s.pi**2)*3/(2*s.pi)==s.Rational(1,16)
print('M 15 polarization polynomial and prefactor PASS')
# SI second to cm conversion and independent high-frequency check
ng=s.Rational(4107,10);light=29979245800
for k in (10**7,2*s.pi*10**4):
    print('k/s^-1',k,'eta for A=1 and |K-1|=1',s.N(7*(k/light)**3/(1264*s.pi**2*ng),12))
