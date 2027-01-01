"""Sturm isolation plus exact sign and multiplicity checks on an algebraic root."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as s
D,p=s.symbols('D p')
Q=s.Rational
a=27*(7*D-16)*(4+D);b=-18*(7*D-16)*(4+D)*(1-2*D)
c=3*(44*D**4+140*D**3-159*D**2+320*D-64)
d=2*D*(16*D**4+112*D**3+105*D**2+91*D-26)
F=a*p**3+b*p**2+c*p+d
disc=s.discriminant(F,p)
P=s.Poly(s.cancel(disc/(-2916*D**2*(D+4)*(7*D-16))),D)
assert P.degree()==10 and P.is_irreducible
print('discriminant',s.factor(disc))
print('all real roots of decic',P.intervals(eps=Q(1,10**18)))
l=Q('0.21784478927806946')
r=Q('0.21784478927806948')
assert P.count_roots(0,l)==0 and P.count_roots(l,r)==1 and P.count_roots(r,Q(1,2))==0
assert P.eval(l)>0>P.eval(r)
for i in range(110):
    mid=(l+r)/2
    if P.eval(mid)>0:l=mid
    else:r=mid
print('critical D in',l,r,'approx',s.N((l+r)/2,42))
A=b*b-3*a*c
u=s.cancel((9*a*d-b*c)/(2*A))
def num(f):return s.Poly(s.fraction(s.cancel(f))[0],D)
def sign(f):
    g,h=s.fraction(s.cancel(f))
    for w in (g,h):assert s.Poly(w,D).count_roots(l,r)==0
    return s.sign(f.subs(D,l))
for expr in [F,s.diff(F,p)]:
    w=expr.subs(p,u)
    assert num(w).rem(P).is_zero and sign(s.fraction(s.cancel(w))[1])!=0
assert sign(a)<0 and sign(A)>0
assert sign(s.diff(F,p,2).subs(p,u))>0 and sign(s.diff(F,D).subs(p,u))>0
assert sign(u)>0 and sign(3*u+2*D-1)<0
print('p* approx',s.N(u.subs(D,l),34),'F=Fp=0; Fpp>0, FD>0; p>0, mu<0; remaining root',s.N((-b/a-2*u).subs(D,l),25))
for t,nroots in [(Q('0.2178'),1),(Q('0.217844'),2),(Q('0.2179'),0)]:
    f=s.Poly(F.subs(D,t),p)
    print(t,'all real roots',f.intervals(eps=Q(1,10**8)),'in (0,0.32)',f.count_roots(0,Q(32,100)))
    assert f.count_roots(0,Q(32,100))==nroots
    assert (Q(32,100)*(3*Q(32,100)+2*t-1)*(4+t)/(9*t))>Q(1,4)
    if t<l:assert f.eval(Q(1,1500))<0
    else:assert f.eval(0)>0
print('double root with transversal unfolding certified')
