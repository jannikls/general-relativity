"""Exact Bernstein positivity certificates. No floating point decisions."""
import io,sys
from pathlib import Path
import sympy as s
export=io.StringIO()
from math import comb
r=s.Rational
y,x,p=s.symbols('y x p')
def avg(f):
    a=s.Poly(f,p)
    return sum(c*sum(comb(i,j)*3**j*(-1)**(i-j)*r(1,2*j+1) for j in range(i+1))/2**i for (i,),c in a.terms())
def positive_univariate(f,left,right):
    num,den=s.cancel(f).as_numer_denom()
    for part in [num,den]:
        a=s.Poly(part,y,domain=s.QQ)
        assert a.LC()!=0
        # exact dyadic partition
        for k in range(16):
            u=left+(right-left)*k/16;w=(right-left)/16
            b=a.shift(u);n=b.degree()
            coeff=[b.nth(j)*w**j/comb(n,j) for j in range(n+1)]
            values=[sum(comb(i,j)*coeff[j] for j in range(i+1)) for i in range(n+1)]
            assert min(values)>0,(k,min(values),float(min(values)),n)
        print('degree',n,'positive on',left,right)
        print(n,s.numer(left),s.denom(left),s.numer(right),s.denom(right),*(a.nth(i) for i in range(n+1)),file=export)
def single():
    a=3*y/(11+24*y); lam=2-r(57,5)*y; k=r(151,100)*lam
    cap=r(87,500)
    assert a.subs(y,cap)<r(35,1000)
    assert 210/(1-r(35,1000))**11<330
    assert (1+6*r(35,1000)**2/5+3*r(35,1000)**4/35)<r(1002,1000)**4
    assert (1+2*r(1002,1000)+3*r(1002,1000)**2)/4 < r(151,100)
    z,t=s.symbols('z t')
    v=1-z*p
    grad=2*v+48*(v-1)-12*y*(1-p)*(1+7*z*p+28*z**2*p**2+84*z**3*p**3)-t*v**3
    var=avg(grad**2)-avg(grad)**2
    er=r(21,20)*var.subs({z:a,t:lam})+21*(18*y*330*a**4)**2
    base=1+5*a**2+2*y*(1-6*a/5+3*a**2-56*a**3/35)-lam/4*(6*a**2/5-8*a**3/35+3*a**4/35)
    assert s.expand(avg((1-p)*(1+6*z*p+21*z**2*p**2+56*z**3*p**3))-(1-6*z/5+3*z**2-56*z**3/35))==0
    cut=s.solve(k-1,y)[0]
    for lo,hi,c in [(s.Integer(0),cut,k-1),(cut,cap,0)]:
        lb=s.cancel(base-er/(4*(25-7*k))-c*r(17,50)**2*y**4)
        positive_univariate(lb,lo,hi)
        positive_univariate((lb**2-1-4*y-4*r(46,55)*y**2)/y**3,lo,hi)
    print('single all spin PASS 46/55')
def twist():
    # x = sqrt(h)/y, s = sqrt(h)
    S=x*y
    Q=1+S*(r(867,1000)*(1+S*S/2)+3*S/2)
    f=s.cancel(((Q*(1+S**2)+2*y)**2-(1+4*y+4*r(303,1000)*y**2)*Q**2)/y**2)
    # First map x in [0,infinity] to [0,1] projectively, y to [0,1] linearly.
    F=s.Poly(f,x,y);n,m=F.degree_list()
    b=[[sum(F.coeff_monomial(x**i*y**j)*r(comb(k,j),comb(m,j)*4**j*comb(n,i)) for j in range(k+1)) for k in range(m+1)] for i in range(n+1)]
    def bisect(v):
        a,b=[],[]
        while v:
            a.append(v[0]);b.append(v[-1]);v=[(z+w)/2 for z,w in zip(v,v[1:])]
        return a,b[::-1]
    def test(b,depth):
        if min(map(min,b))>=0:
            return 1
        assert depth<32, (depth,float(min(map(min,b))))
        left,right=zip(*(bisect(row) for row in b))
        return test(list(zip(*left)),depth+1)+test(list(zip(*right)),depth+1)
    print('twist',n,m,'boxes',test(b,0),'PASS 303/1000')
if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--check']):
        raise SystemExit('run python3 src/bounds.py [--check] with assertions enabled')
    single()
    twist()
    path=Path('inputs/bern.in')
    derived=export.getvalue().encode('ascii')
    if sys.argv[1:]:
        if path.read_bytes()!=derived:
            raise SystemExit('Bernstein coefficient mismatch')
        print('All eight derived polynomials match')
    else:
        path.write_bytes(derived)
