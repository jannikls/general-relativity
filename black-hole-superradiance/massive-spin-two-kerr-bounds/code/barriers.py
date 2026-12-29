if not __debug__:
    raise SystemExit("Unoptimized Python required")
import sympy as s
from pathlib import Path
u,j,x,t,r,m=s.symbols('u j x t r m')
z=j*u**2
d=1-2*u+z
A=(1+z)**2-z*d*(1-x)
b=m*m
B=2+b*r**3
U=2/r**3+b+(24*(1-r)*b+6*r**3*(r-4)*b*b)/B**2
D=s.factor(s.diff((1-2/r)*U,m))
lines=[]
def bern(name,expr,*xs):
    P=s.Poly(expr,*xs).clear_denoms(convert=True)[1].primitive()[1]
    if P.eval(dict.fromkeys(xs,0))<=0:raise ValueError(name)
    lines.append('{ Bernstein<%d> net({%s});'%(len(xs),','.join(map(str,P.degree_list()))))
    for powers,c in P.terms():
        if abs(c)>=2**63-1:
            lines.append('{ Rational a; require(!fmpz_set_str(fmpq_numref(a.v),"%s",10),"integer"); net.add({%s},a); }'%(c,",".join(map(str,powers))))
            continue
        lines.append('net.add({%s},%sL);'%(','.join(map(str,powers)),c))
    lines.append('std::cout << "%s " << net.certify().size() << " leaves\\n"; }'%name)
bern("lapse denominator",2*A-1,u,j,x)
bern("exterior 1-alpha^2 factor",s.cancel((A-(1+z*x)*d)/u),u,j,x)
for sign in [1,-1]:
    P=s.cancel((50+sign*D).subs({r:2/u,m:(17+t)/100}))
    num,den=P.as_numer_denom()
    bern('height numerator '+str(sign),num,u,t)
    bern('height denominator '+str(sign),den,u,t)
# U >= -3/r^2 for r>=4; below small mass cutoff on 2<=r<=40
bern('small mass',s.cancel((((1-2/r)*U+s.Rational(9,200)**2)*B**2*r**4).subs({r:2+38*u,m:t/1000})),u,t)
# r>=100, mu>=0.17
bern('exit',s.cancel((U*B**2).subs({r:100/u,m:(17+28*t)/100})*u**6),u,t)
Path('barriers.inc').write_text('\n'.join(lines)+'\n')
