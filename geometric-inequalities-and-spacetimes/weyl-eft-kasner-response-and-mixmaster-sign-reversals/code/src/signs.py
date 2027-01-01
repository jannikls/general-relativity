"""Directional roots, lapse/response formulas, and single-wall sign tests."""
from guard import archive, files
files('forces.json')
import json, sympy as s
data=json.load(open('forces.json'))
u,p,t,L=s.symbols('u p t L')
D=1+u+u*u
P=[-u/D,(u+1)/D,u*(u+1)/D]
e=p*(1-p)
z=p*e
def energy(op,x,v):
    return s.expand(sum(s.Rational(d)*v[0]**i*v[1]**j*v[2]**k*s.prod(b**int(a) for a,b in zip(key.split(','),x))
             for key,rows in data[op]['energy'].items() for i,j,k,d in rows))
def roots(f):
    n=s.Poly(s.cancel(f).as_numer_denom()[0],u)
    boxes=s.intervals(n,eps=s.Rational(1,10**13),inf=1)
    if not (len(boxes)==1 and boxes[0][1]==1): raise AssertionError('signs.py check 15')
    print(s.factor(n.as_expr()),boxes,'~',float(boxes[0][0][0]))
for k,F,M,pm,g in [(4,48*z**2,-48*(e**2-2*z/3),32*z,16*z*(2-9*z)/3),
                   (6,256*z**2,512*z*e,1536*z**2,1152*z**2/5)]:
    pressure=s.factor((F+k*((s.S(1)/2-2*p)*M+pm/2)-k*(k-1)*M/2)/2)
    src=pressure+(k-2)*F/4
    h=(p*g-src)/k
    for name,y in [('pressure',pressure),('source',src),('h',h),('drift',h-p*g)]:
        print(k,name,'divided by z',s.factor(y/z))
        for i in range(3):
            f=s.cancel(y.subs(p,P[i]))
            if i==1 and k==4: roots(f)
            else:
                if not (not s.intervals(s.Poly(f.as_numer_denom()[0],u),inf=1)): raise AssertionError('signs.py check 27')
    H=[s.cancel(h.subs(p,j)) for j in P]
    T=[s.diff(j,u) for j in P]
    print('tangential',s.factor(sum(j*r for j,r in zip(H,T))/sum(j*j for j in T)))
    print('ratio shift',s.factor((H[2]-u*H[1])/P[1]))
a=u*t
v=(a,1-a,u**2-a)
x=(2*u*s.sqrt(1-t*t),0,0)
q=u*u+u**-2
coeffs={}
for op,C in zip(('J','X2','Y2'),[16*u**6*(4*q*q-15*q+2),256*u**8*(-3*q*q+14*q+56),256*u**8*(41*q+26)]):
    A=energy(op,x,v)
    coeffs[op]=A
    if not (s.cancel(A.subs(t,0)-C)==0): raise AssertionError('signs.py check 40')
    print('BII',op,'u=2 values t=-1,0,1', [A.subs({t:i,u:2}) for i in [-1,0,1]])
    print('BII',op,'u=2 interior zeros',s.intervals(s.Poly(A.subs(u,2),t),inf=-1,sup=1,eps=s.Rational(1,10**8)))
    # Rational, non-LRS, full IX. Satisfies K=R exactly in the GR limit.
    eps=s.Rational(1,100)
    ix=energy(op,(4,eps,eps),(0,1,4-4*eps))
    if not (ix>0): raise AssertionError('signs.py check 46')
    print('IX',op,ix,float(ix))
mix=(coeffs['X2']+coeffs['Y2']).subs(u,2)
print('BII u=2 equal positive pair energy',s.factor(mix))
print('roots',s.intervals(s.Poly(mix,t),inf=-1,sup=1,eps=s.Rational(1,10**10)))
# First-order normal-form ambiguity, test fifth-order scalar JX
Z=s.Symbol('Z')
print('JX rho',s.expand((9*(48*Z**2*16*Z)-4*(32*Z*16*Z+48*Z**2*48*Z))/2))
print('PASS')
