"""Exact commuting symbols, Euler obstruction, pole and flag tests."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import sympy as s
import itertools
from fractions import Fraction
print("SymPy",s.__version__)
P,B,Z,T,k=s.symbols('P B Z T k')
x=P*B*Z*T*k**2
u=P**2*Z*k/B; ub=B**2*T*k/P
z=P**3*Z**2*T*k**3;zb=B**3*T**2*Z*k**3
h=s.Matrix([[1+x,zb],[z,1-x+x**2]])
W=s.Matrix([[-u,1-x],[1,ub]])
adj=s.Matrix([[-ub,1],[1-x,u]])
assert (adj*W-h).applyfunc(s.cancel)==s.zeros(2)
assert s.cancel(W.det())==-1 and s.cancel(h.det())==1 and s.cancel(z*zb-x**3)==0
r=s.symbols('r',nonzero=True)
rot={P:P*r,B:B/r,Z:Z*r,T:T/r}
for a,q in [(u,4),(ub,-4),(x,0),(z,4),(zb,-4)]:
    assert s.cancel(a.subs(rot,simultaneous=True)-a*r**q)==0
def phase(p):return s.simplify(p**2/s.conjugate(p))
assert (phase(1),phase(s.I),phase(1+s.I))==(1,-s.I,-1+s.I)
print("W*W=h det h=1 det W=-1, 5 U(1) identities; F(1),F(i),F(1+i)",*[phase(p) for p in (1,s.I,1+s.I)])
def weights(*tuples):
    return tuple(sum(t*v[i] for t,v in tuples) for i in range(4))
hp,hm,l=(2,2,2,1),(2,2,-2,1),(1,1,0,0)
p,pb,eta=(2,1,1,1),(2,1,-1,1),(1,0,1,0)
print("beta and u/k quantum numbers",weights((1,hp),(1,l),(-1,hm)),weights((2,p),(-1,pb),(1,eta)))
Pj=s.symbols('p:7');Mj=s.symbols('m:7')
def D(e):
    return s.cancel(sum(s.diff(e,t)*v for V in (Pj,Mj) for t,v in zip(V,V[1:])))
p,m=Pj[0],Mj[0]
beta=Pj[1]/m; bc=Mj[1]/p
assert s.simplify(beta.subs({t:r*t for t in Pj+Mj})-beta)==0
tr2=2*D(beta)*D(bc)
assert s.cancel(s.diff(tr2,Pj[2],Mj[2])-2/(p*m))==0
area=bc*D(beta)-beta*D(bc)
E=s.cancel(s.diff(area,p)-D(s.diff(area,Pj[1]))+D(D(s.diff(area,Pj[2]))))
print("d2 tr / dp_2 dm_2",s.factor(s.diff(tr2,Pj[2],Mj[2])),"Euler p, coeff of m3",s.factor(s.diff(E,Mj[3])))
assert E!=0
print("neutral trace derivative denominator",s.factor(s.denom(D(D(p*m)/(p*m)))))
F,H,g,a,b,c,e,t=s.symbols("F H g a b c e t")
A=F+t*g;Y=t*a;U=t*b;V=t*c;Q=H+t*e
I=A*Q-4*Y*V+3*U**2
J=A*U*Q+2*Y*U*V-U**3-A*V**2-Y**2*Q
for pol,n,expected in [(I**2*J,7,2),(I**4,8,2),(I*J**2,8,3)]:
    f=s.Poly(pol,F,H,t)
    vals=[s.factor(f.coeff_monomial(F**(n-j-2)*H**2*t**j)) for j in range(expected+1)]
    assert not any(vals[:-1]) and vals[-1]!=0
    print("C",n,"first coefficients",vals)
    if n==7:assert s.expand(vals[-1]-(3*b*e-c**2))==0
types=[v for v in itertools.combinations_with_replacement(range(-12,17),4) if sum(v)==4]
slots=lambda v,N:sum(max(0,(N-t)//2+1) for t in v)
gr=(0,0,2,2)
allowed=[v for v in types if all(slots(v,k)<=slots(gr,k) for k in range(-13,18))]
print("order types, survivors",len(types),allowed)
assert len(types)==771 and allowed==[gr]
# Left ordered x = -y^2 d_y^2. Adjoint does not preserve x.
y=s.symbols('y')
act=lambda f:-y**2*s.diff(f,y,2)
adjact=lambda f:-s.diff(y**2*f,y,2)
print("naive transverse x versus adjoint on 1",act(1),adjact(1))
assert act(1)!=adjact(1)
# Formal series with zero radius has no numerical positivity interval from its jet.
# For comparison 1+delta D reduces to 1 but has no polynomial inverse over the generic field.
d,k=s.symbols("d k")
assert s.degree(1+d*k,k)==1 and (1+d*k).subs(d,0)==1
print("pole control: 1+d*k generic degree 1, special degree 0")
# Exact example of loss under reversing nested expansions
f=d/(d+k)
print("two iterated specializations",s.limit(s.limit(f,k,0),d,0),s.limit(s.limit(f,d,0),k,0))
assert s.limit(s.limit(f,k,0),d,0)!=s.limit(s.limit(f,d,0),k,0)
print('COMPLETE')
