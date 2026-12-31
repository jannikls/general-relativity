"""Re-derive both variational tests. Root counts use Sturm, twist uses positive-orthant maps."""
from integrity import T
import sympy as s
from math import comb
from fractions import Fraction as F
x,z,a,y,u,b=s.symbols('x z a y u b')
P=(3*z**2-1)/2
R=s.Rational
def mean(p):
    terms=s.Poly(p,z).terms()
    return sum(c/(i+1) for (i,),c in terms if i%2==0)
def positive(p,X,l,h):
    f=s.Poly(p,X,domain=s.QQ)
    assert f.eval(l)>0 and f.eval(h)>0
    assert f.count_roots(l,h)==0
    return f.degree()
def cap():
    # Degree 16 decimal subsolution, cap is also obtained independently by sphere.py
    c=[124398878150,-4334270642,-177895938,-8782559,-470022,-26347,-1522,-90,-5]
    g=sum(R(v,10**11)*s.legendre(2*i,z) for i,v in enumerate(c))
    assert c[0]-sum(abs(v) for v in c[1:])>10**11
    eq=s.Poly(g,z)**7*s.Poly(s.diff((1-z*z)*s.diff(g,z),z)-g/4,z)+s.Poly(9*(1-z*z)/4,z)
    # Positivity on [0,1] via t=z^2 and t=u/(1+u)
    f=s.Poly(0,u)
    for (j,),v in eq.terms():
        assert not j%2
        f+=s.Poly(v*u**(j//2),u)*s.Poly(1+u,u)**(64-j//2)
    assert f.degree()==64 and min(f.all_coeffs())>0
    Y=1/mean((s.Poly(g,z)**4).as_expr())**2
    assert Y<R(17387,100000)
    print('degree 16 subsolution PASS, cap',Y.evalf(24))
def by():
    # Derive quadrupole moments directly by integrating in z.
    v=1-a*P; W=1-P;lam=2-57*y/5;k=151*lam/100
    def series(n): return sum(comb(n+i-1,i)*(a*P)**i for i in range(4))
    L=2*v-8*s.diff((1-z*z)*s.diff(v,z),z)-12*y*W*series(7)-lam*v**3
    var=mean(L**2)-mean(L)**2
    err=21*var/20+21*(12*y*R(3,2)*330*a**4)**2
    B=mean(v**2+4*(1-z*z)*v.diff(z)**2+2*y*W*series(6)-lam*(v**4-1)/4)
    A=3*y/(11+24*y);Y=R(87,500); r=R(35,1000);v4=R(1002,1000)
    assert A.subs(y,Y)<r and lam.subs(y,Y)>0 and 25-7*k.subs(y,0)>0
    assert (1+2*v4+3*v4**2)/4<R(151,100) and (1+6*r**2/5+3*r**4/35)<v4**4
    assert 210/(1-r)**11<330 and 12*(1-7*r/5)>R(57,5)
    assert 1-R(7,6)*R(8,15)*Y**2>R(9,10)**2 and R(7,6)*R(8,15)/R(19,10)<R(17,50)
    cut=s.solve(k-1,y)[0]
    rows=iter((T/'inputs/bern.in').read_text().splitlines())
    for lo,hi,c in [(0,cut,k-1),(cut,Y,0)]:
        m=s.cancel((B-err/(4*(25-7*k))).subs(a,A)-c*R(17,50)**2*y**4)
        rhs=s.cancel((m*m-1-4*y)/4/y**2)
        assert rhs.subs(y,0)==R(46,55)
        degrees=[]
        for expr in (m,s.cancel(4*(rhs-R(46,55))/y)):
            for part in expr.as_numer_denom():
                degrees.append(positive(part,y,lo,hi))
                n,i,j,l,h,*cs=map(int,next(rows).split())
                assert (n,R(i,j),R(l,h))==(degrees[-1],lo,hi)
                assert cs==s.Poly(part,y).all_coeffs()[::-1]
        print('Sturm positive, no zeros',lo,hi,degrees,'coefficient files match exactly')
    assert next(rows,None)==None
    assert rhs.subs(y,0) < R(46,55)+R(1,10**12)
    print('REJECT 46/55 + 1e-12 by the exact value of this relaxation at zero')
    Y=R(17387,100000)
    assert R(2190891,10**6)**2>R(144,30) and R(19052,10**4)**2>R(28**2,216)
    d=R(3371,10000)
    positive(d-R(2190891,10**6)*x+11*x*x/3-R(19052,10**4)*Y*x**3-R(49,36)*Y**2*x**4,x,0,1)
    print('older bounds',4*R(1,5)-2*Y/5+Y**2/25,1-d*(R(1,2)+Y)+Y**2*d**2/4)
    D=1-z*z;v=-D**3/80
    assert s.cancel(v.diff(z,2)-24*v/D**2-3*D**2/8)==0
    # Mean normalization at second order
    w=1-a*y*P-3*a*a*mean(P**2)*y*y/2
    assert s.series(mean(w**4),y,0,3).removeO()==1
    m=mean(w**2+4*(1-z*z)*w.diff(z)**2+2*y*W*(1+6*a*y*P))
    c=s.expand(m**2).coeff(y,2)/4
    assert c.subs(a,R(1,5))==R(106,125) and c.subs(a,R(3,11))==R(46,55)
    print('small-spin C',c,'BY',R(106,125),'J^4',R(106,125)/64)
def twist():
    assert R(867,1000)**2>R(3,4)
    q=1+R(867,1000)*x*y*(1+x*x*y*y/2)+3*x*x*y*y/2
    f=s.Poly(s.cancel(((q*(1+x*x*y*y)+2*y)**2-(1+4*y+R(303,250)*y*y)*q*q)/y**2),x,y)
    assert f.degree_list()==(10,8)
    # x in [0,1] or [1,infty), y in either eighth. Map each directly from u,b>=0.
    def chart(l,h,c,d):
        v=s.Poly(0,u,b)
        for (i,j),r in f.terms():
            t=(l+h*u)**i*(1+u)**(10-i) if h is not None else (l+u)**i
            v+=s.Poly(r*t,u,b)*s.Poly((c+d*b)**j*(1+b)**(8-j),u,b)
        if min(v.coeffs())<0:
            assert h!=None and h-l>R(1,64)
            return chart(l,(l+h)/2,c,d)+chart((l+h)/2,h,c,d)
        print('twist orthant',l,h,c,d,'positive coefficients',len(v.coeffs()),'min',min(v.coeffs()))
        return 1
    print('orthants',sum(chart(l,h,c,c+R(1,8)) for l,h in [(s.S(0),s.S(1)),(s.S(1),None)] for c in (0,R(1,8))))
    # Negative test with the same envelope Q
    bad=(f.as_expr()-4*R(16,1000)*q**2).subs({x:1,y:R(1,4)})
    assert bad<0
    print('REJECT 0.319 envelope at x=1,y=1/4',bad)
def disk():
    p,w=F(1,20),F(1,25)
    S=(1+p)**2/(1-w)**7-1-7*w
    L=7*((1+p)**2/(1-w)**8-1)/8
    Z=F(24**2*840**3+840**4//4+302**2*840**2,272**4)
    assert S/8<F('0.024') and L<F('0.463') and 18+17*S<24 and (1+w)**4*700<840 and Z<100
    print('disk',float(S/8),float(L),float(Z))
if __name__=='__main__':disk();cap();by();twist()
