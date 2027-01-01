"""Stationary-phase consistency tests on each reported fit.
Run with arguments 256 4096 next to the read-only budget.py and fits.txt.
"""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
exec(Path('budget.py').read_text().split('print(json.dumps(dict(bits')[0])
print('precision',ctx.prec,'segments',num)
def curv(c,V,e):
    return sum(val*V**k*(k*(k-3)*V.log()**j+(2*k-3)*j)
               for (k,j),val in zip(terms,c))/(40*3/(128*e)*V**-5)
def bracket(fun,lo,hi):
    if fun(lo)<0: return 'already negative'
    assert fun(lo)>0 and fun(hi)<0
    for _ in range(60):
        mid=(lo+hi)/2
        if fun(mid)>0: lo=mid
        else:
            assert fun(mid)<0
            hi=mid
    return lo.union(hi).str(10)
for line in open('fits.txt'):
    _,d,m1,m2,old,a,t,u,v=line.split()
    m1,m2,old,a,t,u,v=map(R,(m1,m2,old,a,t,u,v))
    if m2==10: continue
    e=m1*m2/(m1+m2)**2
    m=(m1+m2)*G
    mc=m*e**R('.6')
    hi=1/(6*R(6).sqrt()*pi*m)
    lo=R(20) if d=='LVK' else R(3)
    if d=='LISA':
        lo=max(R('.0001'),(hi**(-R(8)/3)+4*31500000*256*pi**(R(8)/3)*mc**(R(5)/3)/5)**(-R(3)/8))
    fit=[a,1/(4+t.exp()),u.tanh(),v.tanh()]
    vf=lambda f:(pi*m*f)**(R(1)/3)
    vhi=vf(hi)
    cgr=gr(e,[R(0),e,spin,R('.1')])
    cfit=gr(e,fit)
    sig=lambda f:curv(cgr,vf(f),e)-B/(B+vf(f)**2)
    tmp=lambda f:curv(cfit,vf(f),e)
    cutoff=hi*(fit[1]/e)**R('.6')/a.exp()
    total,part=R(0),R(0)
    for i in range(num):
        f=lo*((hi/lo).log()*(2*i+1)/(2*num)).exp()
        vel=vf(f)
        wt=vel**-4/psd(d,f)/(1+B/vel**2)
        total+=wt
        if f<cutoff: part+=wt
        else: assert f>cutoff
    print(d,float(m1),float(m2),'curvatures at hi',show(sig(hi)),show(tmp(hi)),
          'sign changes Hz',bracket(sig,lo,hi),bracket(tmp,lo,hi),
          'grid retained power square root',show((part/total).sqrt()))
    assert sig(hi)<0 and tmp(hi)<0
print('PASS curvature red flags')
