"""Cross-host verification of continuous frequency integrals."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import arb as R, ctx
from pathlib import Path
import json,re,csv
ctx.prec=256
names=['setA','setB','setC']
hosts=['runA','runB','runC']
ref={}
trials={}
delta=R(0)
for name,host in zip(names,hosts):
    for bits in (256,512):
        tag=f'{name}-{bits}'
        meta,*rows=map(json.loads,Path(tag+'.fisher').read_text().splitlines())
        grid=list(map(json.loads,Path(tag+'-PN.jsonl').read_text().splitlines()))[1:]
        assert len(rows)==len(grid)==9 and meta==dict(bits=bits,host=host,threads=1)
        for a,b in zip(rows,grid):
            d,m=a['det'],a['masses']
            assert b['det']==d and b['masses']==m and len(a['fisher'])==10
            for key,vals in a['fisher'].items():
                assert len(vals)==2
                for i,x in enumerate(vals):
                    idx=d,*m,key,i
                    val=R(x)
                    other=ref.setdefault(idx,val)
                    assert val>0 and val.overlaps(other)
                    delta=max(delta,abs(val/R(b['fisher'][key][1+i])-1))
        lines=Path(tag+'.continuous').read_text().splitlines()
        assert len(lines)==10 and lines[-1]=='PASS continuous overlap bounds'
        assert lines[0]==f'precision {bits} threads 1 host {host}'
        fits=[b for b in grid if 'fit' in b]
        assert len(fits)==8 and len({(b['det'],*b['masses']) for b in fits})==8
        for line,b in zip(lines[1:-1],fits,strict=True):
            d,m,n=line.split()[:3]
            fields=list(map(R,re.findall(r'\[[^\]]+\]',line)))
            assert len(fields)==5
            slope,ff,cap,lo,hi=fields
            assert (d,float(m),float(n))==(b['det'],*b['masses'])
            assert slope.overlaps(R(b['fit']['slope'])) and abs(ff-R(b['fit']['ff']))<R('1e-5')
            assert lo.overlaps(3/(1-ff**2).sqrt()) and hi.overlaps(3/(1-cap**2).sqrt())
            assert R('0.945')<ff<cap<R('.9979595') and 9<lo<hi<47
            for i,val in enumerate(fields[1:]):
                other=trials.setdefault((d,m,n,i),val)
                assert val.overlaps(other)
        print(tag,'checked',len(rows)*20,'Fisher bounds and',len(lines)-2,'overlap intervals')
assert len(ref)==180 and len(trials)==32 and delta<R('1e-5')
print('max midpoint to continuum relative Fisher difference',delta.str(8))
with open('continuous.csv','w') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(['det','m1','m2','term','SNR2_arb','SNR6_arb'])
    for (d,a,b,k,i),v in ref.items():
        if i==0: writer.writerow([d,a,b,k,v.str(10),ref[d,a,b,k,1].str(10)])
print('PASS all six sets of continuous integrals')
