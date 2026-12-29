"""Orbit 4. Exact root counts after different input rounding operations."""
import sympy as s
from verify_4orbits import csv,R,m,solve,log
m.dps=160
with open('orbits.csv') as f:row=list(csv.DictReader(f))[3]
r=s.Symbol('r')
values=['.99999',row['E'],row['L'],row['Q']]
for name,nums in [('decimal',list(map(s.Rational,values))),
                  ('binary64 E,L,Q',[s.Rational(values[0]),*map(lambda v:s.Rational(float(v)),values[1:])]),
                  ('binary64 a,E,L,Q',[s.Rational(float(v)) for v in values])]:
    poly=s.Poly(R(*nums,r),r)
    count=poly.count_roots(-s.oo,s.oo)
    print(name,'real roots',count,'discriminant sign',s.sign(poly.discriminant()))
    print('isolations (midpoints shown)',[s.N((i+j)/2,23) for (i,j),_ in poly.intervals(eps=s.Rational('1e-32'))])
    assert count==(2 if name=='binary64 E,L,Q' else 4)
    if name=='binary64 a,E,L,Q':
        brackets=[i for i,j in poly.intervals(eps=s.Rational('1e-32'))]
        gap=brackets[2][0]-brackets[1][1],brackets[2][1]-brackets[1][0]
        assert s.Rational('7.485e-8')<gap[0]<gap[1]<s.Rational('7.495e-8')
        print('spurious gap',s.N(gap[0],16))
a=m.mpf('.99999')
p,e,x=map(m.mpf,[row[j] for j in 'pex'])
def slope(t):
    E,L,Q,A,B,C,D=solve(a,t,e,x)
    return m.diff(lambda r:R(a,E,L,Q,r),B)
critical=m.findroot(slope,(p,p-m.mpf('1e-12')))
E,L,Q,A,B,C,D=solve(a,p,e,x)
log('fixed (e,x) p-p_sep',p-critical,'R(midgap)',R(a,E,L,Q,(B+C)/2))
assert critical<p and abs(slope(critical))<m.mpf('1e-130')
with open('sensitivity.csv','w') as f:
    writer=csv.writer(f)
    writer.writerow(['gap_lower','gap_upper','p_minus_psep','Rmid'])
    writer.writerow([*(str(s.N(t,30)) for t in gap),m.nstr(p-critical,40),m.nstr(R(a,E,L,Q,(B+C)/2),40)])
