if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Substitute the fifth field including its primitives into the conformal equations."""
import probe_check as pc
from probe_check import *
def correction(r):
    a,b,d,e,f=[
        (50874723,30748329,463384233,1017488547,154461411),
        (51467643,31209489,470894553,1034024427,156964851),
        (47830743,28380789,424827153,932595327,141609051)][r]
    return (L(C**8*X**3*Q(10935,128),-8)-L(C**7*X**2*Q(a,98560),-7)+
            L(C**5*Q(b,35200)-C**2*Q(d,246400)+C*Q(e,492800)-Q(f,246400),-5))

def integral_part(r):
    m=2 if r else 0
    x=L(X)
    d=correction(r)
    # conformal RW metric for f=sin^3, without the linear gauge correction
    a=6*c*s*s*(1-2*s*s)
    h=plus(*(scale(rw(2,m,k,'p',[-a,a,6*c*s*s,12*k*c*c*s*s*s]),
                   k if r==2 else 1) for k in [-1,1]))
    def action(f):return ein([scale(h,f)],1)[0][1]
    assert not any(action(1).values())
    j=action(x)
    u=action(x*x)
    return plus(scale(j,d-x*d.deriv(1)),scale(u,d.deriv(1)*Q(1,2)))

def verify(spec):
    vals={k:Q(a)+spec*Q(b) for k,a,b in [line.split() for line in (root/'coefficients.tsv').read_text().splitlines()[1:]]}
    def rate(u):
        return u.deriv(0)*vals['omega4']+extract(u,1)*P**6*vals['b4']-extract(u,6)*P*vals['c4']
    code=inspect.getsource(ein)
    for name in ['g[n-2][a,b]','gam[n-2][k,a,b]']:
        code=code.replace(name+'.deriv(r)*om2','slow('+name+')+(rate('+name.replace('n-2','n-4')+') if n>=4 else zero)')
    assert code.count('rate(')==2
    ns=dict(globals(),rate=rate)
    exec(code,ns)
    fields=[mat() for j in range(5)]
    for file in ['metric.dat','fifth.dat']:
        for (n,k,r),h in loadfile(file,spec).items():
            for ab,v in h.items():
                sign=(-1)**(ab.count(0)+(r==2))
                fields[n-1][ab]+=v*L(P**[0,1,6][r],j=k)
                if k:fields[n-1][ab]+=v*L(P**[0,1,6][r]*sign,j=-k)
    L.red=red
    L.deriv=deriv
    try:F=ns['ein'](fields,5)[0]
    finally:L.red=original_red; L.deriv=original_deriv
    for v in F[:5]:assert not any(v.values())
    for r in range(3):
        q=column(F[5],r)
        q={ab:L(v.a,v.i,v.d,v.j,2 if r else 0) for ab,v in q.items()}
        rem=plus(q,integral_part(r))
        for ab,v in rem.items():assert not v,(spec,r,ab,len(v.a))
        print('conformal fifth residual zero, pi^2 symbol',spec,'column',r)
if __name__=='__main__':
    for spec in (0,1):verify(spec)
