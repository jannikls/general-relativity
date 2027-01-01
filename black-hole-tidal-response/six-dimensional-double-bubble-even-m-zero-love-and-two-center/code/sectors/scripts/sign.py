"""Projection polynomials for the complete D>0, p>0, mu<=1/4 sign chart.
Import also runs all of the merger assertions."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from merger import *
bound=4*p*(3*p+2*D-1)*(4+D)-9*D
R=s.resultant(F,bound,p)
assert s.expand(R-6561*D**3*(D+4)**2*(960*D**4+8608*D**3+23727*D**2+24768*D+7168))==0
h=(1-2*D)/3
assert s.expand(F.subs(p,h)-54*D**2*(D+4))==0
print('F on mu=0',s.factor(F.subs(p,h)))
print('upper-bound resultant',s.factor(R))
assert s.Poly(s.cancel(d/D),D).count_roots(0,s.oo)==1
assert d.subs(D,Q('0.2178'))<0 and d.subs(D,Q('0.217844'))>0
print('d changes sign once in (.2178,.217844)')
for g in [c,d]:
    L=s.Poly(g.subs(D,D+Q(1,2)),D).all_coeffs()
    print('shift coefficients',L)
    assert min(L)>0
assert s.Poly(F.subs(D,Q(1,2)),p).count_roots(0,Q('.32'))==0
assert bound.subs({D:Q(1,2),p:Q('.32')})>0
# At D=.2178 the region h<=p<=upper is contained in [h,.32].
t=Q('0.2178')
assert s.Poly(F.subs(D,t),p).count_roots(h.subs(D,t),Q('.32'))==0
assert bound.subs({D:t,p:Q('.32')})>0
print('sign chart boundary and connected-cell witnesses OK')
