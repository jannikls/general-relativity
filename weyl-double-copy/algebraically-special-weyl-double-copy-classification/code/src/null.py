"""Opposite null background fields, local commutator eliminates both free functions."""
import sympy as s
r,t,X,g=s.symbols('r t X g')
F=4*X-2*r*t
pg=3*r*g+F*g*g/X
p=lambda f:sum(s.diff(f,z)*d for z,d in zip([r,t,X,g],[r*r,r*t-X,3*r*X,pg]))
P=lambda f:sum(s.diff(f,z)*d for z,d in zip([r,t,X,g],[r*t-X,t*t,3*t*X,F]))
h=-3*X/g
assert s.cancel(p(h)-3*F)==0
E=s.factor(p(F)-P(pg)+2*X*g)
print('commutator obstruction',E)
n=s.numer(E)
R=s.factor(s.resultant(n,s.numer(s.factor(p(n))),g))
print('resultant',R)
assert R!=0
q=s.Symbol('q')
print('r=t=1 normalization',s.factor(R.subs({r:1,t:1,X:q})))
assert s.factor(R.subs({r:1,t:1,X:q}))!=0
# pure sided square, derivative of (2rt-X)v = -3 Xt a/2
K=2*r*t-X
assert s.expand(P(K)-(2*t*K-3*t*X))==0
print('one-sided derivative passed')
