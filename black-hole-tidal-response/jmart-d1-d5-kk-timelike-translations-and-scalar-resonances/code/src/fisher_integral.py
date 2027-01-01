"""Continuous Arb Fisher projection via Acb integrals of analytic moments.
Supply bits, grid size (for comparison), and the corresponding PN jsonl."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from flint import acb as C
exec(Path('budget.py').read_text().split('print(json.dumps(dict(bits')[0])
def run(line,res):
    _,d,m1,m2,*_=line.split()
    m1,m2=map(R,(m1,m2))
    assert res['masses']==[float(m1),float(m2)] and res['det']==d
    m=(m1+m2)*G
    X=m1/(m1+m2)
    e=X*(1-X)
    mc=m*e**R('.6')
    hi=1/(6*R(6).sqrt()*pi*m)
    lo=R(20) if d=='LVK' else R(3)
    if d=='LISA':
        lo=max(R('.0001'),(hi**(-R(8)/3)+4*31500000*256*pi**(R(8)/3)*mc**(R(5)/3)/5)**(-R(3)/8))
    # Meromorphic in log frequency. Every fractional power uses exp.
    norm=psd(d,(lo*hi).sqrt())
    def evaluate(x,k,j):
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
        return norm*((k-4)*lv).exp()*lv**j/noise
    moms={}
    for k,j in sorted(set((a+b,c+l) for a,c in terms for b,l in terms)):
        tol=R('1e-52') if ctx.prec==256 else R('1e-75')
        val=C.integral(lambda x,an:evaluate(x,k,j),(lo/hi).log(),0,
            rel_tol=tol,abs_tol=tol,deg_limit=128)
        assert val.is_finite() and 0 in val.imag
        moms[k,j]=val.real
    ref=[R(0),e,spin,R('.1')]
    gram=Mat([[moms[a+b,c+l]/moms[0,0] for b,l in terms] for a,c in terms])
    design=[unit(0),unit(3)]+[gr(e,ref,j) for j in range(4)]
    patterns=shapes(e,X)
    ans={key:[] for key in patterns}
    for n in (2,6):
        T=Mat(design[:n])
        P=T*gram
        inverse=(P*T.transpose()).inv()
        for key,x in patterns.items():
            w=Mat([x])
            # Recenter the projection coefficients and bound the residual correction.
            c=inverse*P*w.transpose()
            center=Mat([[c[i,0].mid()] for i in range(n)])
            delta=w.transpose()-T.transpose()*center
            err=P*delta
            rms2=(delta.transpose()*gram*delta-err.transpose()*inverse*err)[0,0]
            assert rms2>0
            snr=3/rms2.sqrt()
            refval=R(res['fisher'][key][1 if n==2 else 2])
            assert abs(snr/refval-1)<R('1e-5')
            ans[key].append(show(snr))
    print(json.dumps(dict(det=d,masses=res['masses'],fisher=ans)),flush=True)
print(json.dumps(dict(bits=ctx.prec,threads=ctx.threads,host='replay')),flush=True)
with open(sys.argv[3]) as inp:
    meta=json.loads(next(inp))
    assert meta['bits']==ctx.prec and meta['threads']==1 and meta['n']==num
    for line,entry in zip(open('fits.txt'),inp,strict=True):
        run(line,json.loads(entry))
