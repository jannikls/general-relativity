"""Direct validated angular quadratures, separate from the rational moments."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
import flint, sys, json, platform, hashlib
from flint import acb, arb, ctx, fmpq
from functools import cache
from pathlib import Path
from math import factorial
host=sys.argv[1]
ctx.threads=1
base=Path('certificates')
raw=(base/f'density-{host}.json').read_bytes()
data=json.loads(raw)
def ball(s):return arb(fmpq(s))
def verify(bits):
    ctx.prec=bits
    pi=arb.pi()
    digits=int(bits*0.30103)
    def show(a):return a.str(digits)
    @cache
    def angular(i,j):
        n=i+j-4
        def f(t,analytic):
            return (t.cos()**n-t.sin()**n)*((i-j)*t).cos()
        z=acb.integral(f,0,pi/4)*2/n
        assert z.is_finite() and z.imag.contains(0)
        return z.real
    integrals={}
    coeff={name:[] for name in ['scalar','weyl','photon']}
    table={}
    for index,row in data.items():
        w=int(index)//2
        ss=[arb(0) for _ in range(3)]
        for a,b,s,v,d,u,q in row['terms']:
            value=angular(a,b)
            exact=ball(u)+pi*ball(q)
            assert value.overlaps(exact),(a,b,value,exact)
            integrals[f'{a},{b}']=show(value)
            ss=[x+value*ball(y) for x,y in zip(ss,[s,v,d])]
        S,V,D=ss
        for tr,(p,q) in zip(ss,row['raw']):
            assert tr.overlaps(ball(p)+pi*ball(q))
        for field,x in zip(coeff,[S,-D/2,V-2*S]):
            c=-x*factorial(w-3)/(16*pi)
            p,q=row['coefficients'][field]
            expected=ball(p)/pi+ball(q)
            assert c.overlaps(expected) and c.rel_accuracy_bits()>=bits-80,(field,w,c)
            assert (c>0 if (w%2==1 and not (field=='weyl' and w==3)) else c<0)
            coeff[field].append(c)
            table[f'{index}_{field}']={'direct':show(c),'closed':show(expected),'accuracy':c.rel_accuracy_bits()}
    results={}
    for name,cs in coeff.items():
        ratio=cs[1]/cs[0]
        assert ratio.overlaps(ball(dict(scalar='-637/5',weyl='9079/40',photon='-9149/10')[name]))
        growth=abs(cs[3]/(4*cs[2]))
        assert growth>1
        fraction=-ball(dict(scalar='8/175',weyl='29/175',photon='116/175')[name])*angular(6,6)/(16*pi*cs[1])
        assert fraction>ball('989/1000')
        entry={'ratio':show(ratio),'MHV_fraction_signed':show(fraction),'term12_over_term10_at_s4_abs':show(growth)}
        if ratio<0:entry['balance_mu']=show((-ratio).sqrt())
        def E(m):return sum(c/m**(2*i+2) for i,c in enumerate(cs))
        entry['finite_series']={str(m):show(E(arb(m))) for m in [3,10,20]}
        if name=='scalar':
            lo,hi=arb(11),arb(12)
            for _ in range(bits-90):
                mid=(lo+hi)/2
                if E(mid)<0: lo=mid
                elif E(mid)>0: hi=mid
                else:break
            assert E(lo)<0<E(hi) and hi-lo<ball('1/10000000000')
            entry['sign_change_mu']=show(lo.union(hi))
        results[name]=entry
    return {'bits':bits,'angular_balls':integrals,'coefficients':table,'tests':results}
record={'host':host,'python':platform.python_version(),'arch':platform.machine(),'flint':flint.__version__,
        'density_sha256':hashlib.sha256(raw).hexdigest(),'checks':[]}
for n in [256,512]:
    row=verify(n)
    assert len(row['angular_balls'])==214 and len(row['coefficients'])==21
    record['checks'].append(row)
    print(host,n,len(row['angular_balls']),'moments',len(row['coefficients']),'coefficients',
        min(v['accuracy'] for v in row['coefficients'].values()),'bits minimum',row['tests']['scalar']['sign_change_mu'],flush=True)
(base/f'arb-{host}.json').write_text(json.dumps(record,indent=2)+'\n')
