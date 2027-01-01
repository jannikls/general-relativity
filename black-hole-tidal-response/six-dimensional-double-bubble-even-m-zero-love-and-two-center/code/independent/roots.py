"""Sturm counts and isolation from the cubic, independent of stored decic or family coefficients."""
import sympy as s
if not __debug__:raise SystemExit(2)
D,p,t,u=s.symbols('D p t mu')
R=s.Rational
h=(1-2*D)/3
A=16*D**4+112*D**3+105*D**2+91*D-26
B=44*D**4+140*D**3-159*D**2+320*D-64
F=27*(7*D-16)*(4+D)*p**2*(p-2*h)+3*B*p+2*D*A
k=D*(4+D)*p*F/486
G=4*p*(3*p+2*D-1)*(4+D)-9*D
res=s.factor(s.resultant(F,G,p))
print('boundary',res)
assert all(x>=0 for x in s.Poly(res,D).all_coeffs())
assert s.expand(F.subs(p,h)-54*D**2*(4+D))==0
P=next(b for b,n in s.factor_list(s.discriminant(F,p))[1] if s.degree(b,D)==10)
def isolate(expr,x,l,h):
    f=s.Poly(expr,x)
    assert f.count_roots(l,h)==1
    interval,=[(a,b) for (a,b),m in f.intervals(eps=R(1,10**56)) if l<a<b<h and m==1]
    a,b=interval
    print(x,f.degree(),a,b,s.N(a,50))
    assert f.eval(a)*f.eval(b)<0
    return interval
l,r=isolate(P,D,0,R(1,2))
d0,d1=isolate(A,D,0,R(1,2))
assert d1<l
a,b,c,d=s.Poly(F,p).all_coeffs()
crit=s.cancel((9*a*d-b*c)/(2*b*b-6*a*c))
def fraction(g):return s.cancel(g.subs(p,crit)).as_numer_denom()
for g in (F,F.diff(p)):
    top,bot=fraction(g)
    assert not s.rem(top,P,D) and s.gcd(bot,P,D)==1
for g in [crit,h-crit,F.diff(p,2),F.diff(D)]:
    top,bot=fraction(g)
    z=s.Poly(top*bot,D)
    assert z.eval(l)>0 and not z.count_roots(l,r)
print('coalescing p',s.N(crit.subs(D,l),42))
for e,z in [(R('0.2178'),1),(R('0.217842'),2),(R('0.2179'),0)]:
    poly=s.Poly(F.subs(D,e),p)
    assert poly.count_roots(0,h.subs(D,e))==z and not poly.count_roots(h.subs(D,e),R('0.32'))
    assert G.subs({D:e,p:R('0.32')})>0
K=s.factor(k.subs({D:4*(3*t*t+1)/(9*t*t*(t*t-1)),p:(t*t-1)/(2*(3*t*t-1))}))
print('family',K)
isolate(K.as_numer_denom()[0],t,1,s.oo)
assert K.subs(t,2)>0>K.subs(t,5) and not s.Poly(K.as_numer_denom()[1],t).count_roots(R('1.00001'),s.oo)
g=s.expand(k.subs(p,h+9*D*u/4))
assert all(g.coeff(D,j)==0 for j in range(3)) and g.coeff(D,3)==R(16,27)+26*u/27-8*u**2
print('merger',g.coeff(D,3),'equal',g.coeff(D,3).subs(u,R(1,4)))
