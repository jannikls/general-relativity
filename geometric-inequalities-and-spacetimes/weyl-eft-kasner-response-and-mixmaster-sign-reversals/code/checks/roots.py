"""Exact integer checks supplementary to the two invariant calculations."""
import sympy as s
import json
t = s.Symbol('t')
P = s.Poly(1280*t**5-3424*t**4+2560*t**3+528*t**2-1420*t+465,t)
seq = [s.Poly(f,t).clear_denoms(convert=True)[1].primitive()[1] for f in s.sturm(P.as_expr(),t)]
def signs(x):
    return ''.join('+' if f(x)>0 else '-' if f(x)<0 else '0' for f in seq)
def check(test):
    if not test: raise ArithmeticError
for f in seq:
    print(f.all_coeffs())
for i in [-1,0,s.S.Half,1]:
    print(i,signs(i))
for a in [-6730481221150,7108406402486]:
    lo=s.Rational(a,10**13)
    hi=lo+s.Rational(1,10**13)
    check(P(lo)*P(hi)<0)
    print(lo,hi,signs(lo),signs(hi))
F=json.load(open('evidence/forces.json'))
def pull(name):
    v=[2*t,1-2*t,4-2*t]
    return s.expand(sum((16*(1-t*t))**(int(e.split(',')[0])//2)*s.prod(b**k for b,k in zip(v,row))*s.Rational(row[-1]) for e,rows in F[name]['energy'].items() if e.endswith(',0,0') for row in rows))
x,y=pull('X2'),pull('Y2')
check(s.expand(x+y-36864*P.as_expr())==0)
for f in [x,y,pull('J')]:
    print(s.factor(f),s.Poly(f,t).primitive()[0])
for j in (-19,-14,-6,0,16):
    q=s.Rational(j,20)
    print(q,(100*x+y).subs(t,q))
for F in [t,s.S.Half*t,t+s.S.Half]:
    q=-t if F==t else F
    print(s.Poly(s.cancel((1+t)**5*P.as_expr().subs(t,q/(1+t))),t).all_coeffs())
print('PASS')
