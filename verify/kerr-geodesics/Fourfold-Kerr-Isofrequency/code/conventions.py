"""Verify formulas symbolically and interrogate FLINT independently of the replay."""
import flint
from flint import ctx,arb,acb
from verify_4orbits import m,log,csv
import sympy as s
def identities():
    # Multiply all integrands by sqrt(1-m t). D() represents differentiation
    # of sin(theta) cos(theta) sqrt(1-m t) * f(t) with the same scaling.
    t,n,k=s.symbols('t n m')
    a=1-k*t
    p=1/(1-n*t)
    def D(f):return (1-2*t)*a*f+2*t*(1-t)*(a*s.diff(f,t)-k*f/2)
    def eq(x):assert s.cancel(x)==0
    eq(k*t/a-a/(1-k)+1+k*D(1/a)/(1-k))
    eq(-k*t-a+1)
    eq(2*(k-n)*(n-1)*n*t*p*p-n*a-(k-n)-(n*n-k)*p+n*n*D(p))
    eq((n-k)*t*p/a-p+a/(1-k)-k*D(1/a)/(1-k))
    print('K,E,Pi_n,Pi_m differential identities passed')
def check(n,k,quad=False):
    a,b=arb(str(n)),arb(str(k))
    p=acb.elliptic_pi(acb(a),acb(b))
    assert p.imag.contains(0) and p.real.rel_accuracy_bits()>240
    mpval=m.mpf(p.real.mid().str(105,radius=False))
    ref=m.elliprf(0,1-k,1)+n*m.elliprj(0,1-k,1,1-n)/3
    assert abs(mpval/ref-1)<m.mpf('1e-83')
    if quad:
        # tan(theta) = tan(v)/sqrt(1-n)
        def integrand(v):
            y=(1-n)*m.cos(v)**2
            z=m.sin(v)**2
            return m.sqrt((y+z)/((y+(1-k)*z)*(1-n)))
        q=m.quad(integrand,sorted(set([0,m.sqrt(1-n),m.pi/4,m.pi/2])))
        log('Pi',n,k,mpval,'quadrature rel',abs(q/mpval-1))
        assert abs(q/mpval-1)<m.mpf('1e-80')
    return mpval
if __name__=='__main__':
    m.dps=116
    ctx.dps=126
    print(flint.__version__,flint.__FLINT_VERSION__)
    identities()
    assert abs(check(m.mpf('.75'),m.mpf(0),True)-m.pi)<m.mpf('1e-90')
    assert check(m.mpf('.3'),m.mpf('.7'),True)>check(m.mpf('-.3'),m.mpf('.7'),True)
    a=m.mpf('.99999')
    with open('orbits.csv') as file:
        for i,row in enumerate(csv.DictReader(file),1):
            E,x,Q,A,B,C,D=[m.mpf(row[j]) for j in 'E x Q ra rp r3 r4'.split()]
            h=(A-B)/(A-C)
            k=h*(C-D)/(B-D)
            z=1-x*x
            t=a*a*(1-E*E)*z*z/Q
            poles=[h*(C-q)/(B-q) for q in (1+m.sqrt(1-a*a),1-m.sqrt(1-a*a))]
            args=[(h,k),(z,t)]+[(u,k) for u in poles]
            log('row',i,'1-h,1-m,min |n-m|',1-h,1-k,min(abs(n-w) for n,w in args))
            for n,w in args:check(n,w,i==4)
