"""Rigorous acb quadrature in log f. Each trial uses the actual continuous
model with one fixed time slope (rounded from the midpoint calculation).
The amplitude overlap bounds *all* trial phases for this amplitude family."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from flint import acb as C
exec(Path('budget.py').read_text().split('print(json.dumps(dict(bits')[0])
I=C(0,1)
def primitives_c(y,an):
    t=y*B.sqrt()
    A=((1+I*t).log(analytic=an)-(1-I*t).log(analytic=an))/(2*I*B.sqrt())
    j=[A,(1+B*y*y).log(analytic=an)/(2*B)]
    for k in range(2,10): j.append((y**(k-1)/(k-1)-j[k-2])/B)
    return j
def study(line,res):
    _,d,m1,m2,old,a,t,u,v=line.split()
    m1,m2,old,a,t,u,v=map(R,(m1,m2,old,a,t,u,v))
    assert res['masses']==[float(m1),float(m2)] and res['det']==d
    if m2==10: return
    m=(m1+m2)*G
    X=m1/(m1+m2)
    e=X*(1-X)
    mc=m*e**R('.6')
    hi=1/(6*R(6).sqrt()*pi*m)
    lo=R(20) if d=='LVK' else R(3)
    if d=='LISA':
        lo=max(R('.0001'),(hi**(-R(8)/3)+4*31500000*256*pi**(R(8)/3)*mc**(R(5)/3)/5)**(-R(3)/8))
    fit=[a,1/(4+t.exp()),u.tanh(),v.tanh()]
    diff=[s-z for s,z in zip(gr(e,[R(0),e,spin,R('.1')]),gr(e,fit))]
    top=primitives(R(6).sqrt())
    slope=R(res['fit']['slope']).mid()
    norm=psd(d,(lo*hi).sqrt())
    def evaluate(x,an,kind):
        # x=ln(f/fhi), all nonintegral powers of f use entire exp functions.
        f=hi*x.exp()
        if d=='LVK':
            y=f/215
            power=(R('-4.14')*(x+(hi/215).log())).exp()
            noise=power-5*y**-2+111*(1-y**2+y**4/2)/(1+y**2/2)
        elif d=='ET':
            ly=x+(hi/100).log()
            noise=sum(R(co)*(R(k)*ly).exp() for co,k in [('2.39e-27','-15.64'),('.349','-2.145'),('1.76','-.12'),('.409','1.1')])**2
        else: noise=psd(d,f)
        lv=x/3-R(6).log()/2
        y=(-lv).exp()
        base=norm*y**4/noise
        if kind==0: return base
        amp=1/(1+B*y*y).sqrt(analytic=an)
        if kind!=3: return base*amp**kind
        js=primitives_c(y,an)
        phase=-5*B/(16*e)*(js[6]-top[6]-y**-3*(js[9]-top[9]))-slope*f/hi
        phase+=sum(c*y**(-k)*lv**j for c,(k,j) in zip(diff,terms))
        return base*amp*(I*phase).exp()
    def quad(kind):
        return C.integral(lambda x,an:evaluate(x,an,kind),(lo/hi).log(),0,
            rel_tol=R('1e-12'),abs_tol=R('1e-11'),eval_limit=300000,deg_limit=128)
    one,cap,signal,z=[quad(i) for i in range(4)]
    denom=(one.real*signal.real).sqrt()
    ff=abs(z)/denom
    bound=cap.real/denom
    print(d,float(m1),float(m2),'slope',slope.str(25),'ff',ff.str(12),'cap',bound.str(12),
          'lower',threshold(ff).str(12),'upper',threshold(bound).str(12),flush=True)
    assert ff>R('.945') and ff<bound and bound<R('.9979595')
    assert abs(ff-R(res['fit']['ff']))<R('1e-5')
print('precision',ctx.prec,'threads',ctx.threads,'host','replay')
with open(sys.argv[3]) as inp:
    meta=json.loads(next(inp))
    assert meta['bits']==ctx.prec and meta['threads']==1 and meta['n']==num
    for line,entry in zip(open('fits.txt'),inp,strict=True):
        study(line,json.loads(entry))
print('PASS continuous overlap bounds')
